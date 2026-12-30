#include "parse_sdpa.hxx"
#include "sdpb/matrix/parallel_for.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <sstream>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <string_view>
#include <boost/iostreams/filtering_stream.hpp>
#include <boost/iostreams/device/file.hpp>
#include <boost/iostreams/filter/gzip.hpp>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace Sdpa
{
namespace
{
enum class SDPA_File_Type
{
  // .dat-s
  sparse,
  // .dat
  dense
};

constexpr auto max_size = std::numeric_limits<std::streamsize>::max();

void skip_line(std::istream &is)
{
  is.ignore(max_size, '\n');
}

bool should_skip(const int token, const bool skip_newline)
{
  if(!skip_newline && token == '\n')
    return false;
  return token == ',' || token == '(' || token == '{' || token == '}'
         || std::isspace(token);
}

template <class IStream> void skip_ws(IStream &is, const bool skip_newline)
{
  while(should_skip(is.peek(), skip_newline))
    {
      is.ignore(1);
    }
}

template <class T, class IStream>
T read_number(IStream &is, const bool skip_newline)
{
  T value;
  skip_ws(is, skip_newline);
  is >> value;
  SDPB_ASSERT(is);
  return value;
}

// Read vector of a given size from single line.
// Skip comments at the end of line.
template <class T>
std::vector<T> read_vector(std::istream &is, const size_t size)
{
  std::vector<T> result;
  result.reserve(size);

  for(size_t i = 0; i < size; ++i)
    {
      result.push_back(read_number<T>(is, false));
    }
  skip_line(is);
  SDPB_ASSERT(is.good());
  return result;
}

// https://github.com/vsdp/SDPLIB

// 1. Comments. The file can begin with arbitrarily many lines of comments. Each line of comments must begin with " or *.
template <class IStream>
void read_comments(IStream &is, BigFloat &objective_const)
{
  int next = is.peek();
  SDPB_ASSERT(is.good());
  while(next == '"' || next == '*')
    {
      // Trying to parse:
      // "sdpb.objectiveConst 123.4567"
      {
        std::string line;
        std::getline(is, line);

        std::stringstream ss(line);
        std::string word;
        // Skip opening " or *
        ss.get();
        ss >> word;
        if(word == "sdpb.objectiveConst")
          objective_const = read_number<BigFloat>(ss, false);
      }

      next = is.peek();
      SDPB_ASSERT(is.good());
    }
}

// 2. The first line after the comments contains m, the number of constraint matrices.
// Additional text on this line after m is ignored.
template <class IStream> size_t read_m(IStream &is)
{
  size_t m = 0;
  is >> m;
  skip_line(is);
  SDPB_ASSERT(is.good());
  return m;
}

// 3. The second line after the comments contains nblocks, the number of blocks in the block diagonal structure of the matrices.
// Additional text on this line after nblocks is ignored.
template <class IStream> size_t read_nblocks(IStream &is)
{
  size_t nblocks;
  is >> nblocks;
  SDPB_ASSERT(is.good());
  is.ignore(max_size, '\n');
  return nblocks;
}

// 4. The third line after the comments contains a vector of numbers that give the sizes of the individual blocks.
// The special characters ',', '(', ')', '{', and '}' can be used as punctuation and are ignored.
// Negative numbers may be used to indicate that a block is actually a diagonal submatrix.
// Thus, a block size of -5 indicates a 5 by 5 block in which only the diagonal elements are nonzero.
// Further we'll split a diagonal block into 1x1 blocks.
template <class IStream>
std::vector<int> read_block_sizes(IStream &is, const size_t &nblocks)
{
  return read_vector<int>(is, nblocks);
}

// 5. The fourth line after the comments contains the objective function vector c.
template <class IStream>
std::vector<BigFloat> read_c(IStream &is, const size_t m)
{
  return read_vector<BigFloat>(is, m);
}

// Matrix entry as it stands in the file
struct SDPA_Matrix_Entry
{
  // 0..m
  size_t matrix_index{};
  // 1..n_blocks
  size_t block_index{};
  // indices inside block
  size_t i{};
  size_t j{};
  BigFloat value;
};

// Matrix entry with indices used by solver,
// i.e. after splitting diagonal SDP blocks into 1x1 blocks.
struct Result_Matrix_Entry
{
  // Number of SDP block
  size_t sdp_block_index;
  // Each matrix element is (degree-0) polynomial vector;
  // This is the index inside this vector.
  size_t vector_index;
  size_t i;
  size_t j;
  BigFloat value;

  Result_Matrix_Entry(SDPA_Matrix_Entry &&entry,
                      const SDPA_Block_Structure &block_structure)
      : vector_index(entry.matrix_index), value(std::move(entry.value))
  {
    block_structure.get_element_position(entry.block_index, entry.i, entry.j,
                                         sdp_block_index, i, j);
    SDPB_ASSERT(vector_index <= block_structure.m_dim,
                SDPB_DEBUG_STRING(vector_index));
  }
};

// 6. The remaining lines of the file contain entries in the constraint matrices, with one entry per line.
// The format for each line is
// <matno> <blkno> <i> <j> <entry>
// Here <matno> is the number of the matrix to which this entry belongs,
// <blkno> specifies the block within this matrix,
// <i> and <j> specify a location within the block,
// and <entry> gives the value of the entry in the matrix.
// Note that since all matrices are assumed to be symmetric, only entries in the upper triangle of a matrix are given.

// Remove the next word from the line and return it. Empty at the end of line.
std::string_view next_word(std::string_view &line)
{
  const auto separates
    = [](const unsigned char c) { return bool(std::isspace(c)); };
  const auto begin = std::find_if_not(line.begin(), line.end(), separates);
  const auto end = std::find_if(begin, line.end(), separates);
  const auto word = line.substr(begin - line.begin(), end - begin);
  line.remove_prefix(end - line.begin());
  return word;
}

// The rest of a number after a plus sign, which neither from_chars() nor GMP
// accepts
std::string_view skip_plus(std::string_view word)
{
  if(word.size() > 1 && word.front() == '+' && word.at(1) != '-')
    word.remove_prefix(1);
  return word;
}

size_t parse_index(const std::string_view word)
{
  size_t result{};
  const auto digits = skip_plus(word);
  const char *end = digits.data() + digits.size();
  const auto [parsed_end, error] = std::from_chars(digits.data(), end, result);
  SDPB_ASSERT(error == std::errc() && parsed_end == end,
              "Expected an index, found: \"", word, "\"");
  return result;
}

BigFloat parse_BigFloat(const std::string_view word)
{
  BigFloat result;
  // GMP would stop at a zero byte, and also accepts '@' before an exponent.
  SDPB_ASSERT(word.find_first_not_of("0123456789+-.eE")
                  == std::string_view::npos
                && mpf_set_str(result.gmp_float.get_mpf_t(),
                               std::string(skip_plus(word)).c_str(), 10)
                     == 0,
              "Expected a number, found: \"", word, "\"");
  return result;
}

// Parse whole lines of a sparse file.
// Skip the values of blocks that are not needed.
// Threads call this at the same time, and so should_parse_block.
std::vector<Result_Matrix_Entry> parse_sparse_entries(
  std::string_view text, const SDPA_Block_Structure &block_structure,
  const std::function<bool(size_t block_index)> &should_parse_block)
{
  std::vector<Result_Matrix_Entry> result;
  while(!text.empty())
    {
      const auto line = text.substr(0, text.find('\n'));
      text.remove_prefix(std::min(line.size() + 1, text.size()));
      try
        {
          auto rest = line;
          const auto matrix_index = next_word(rest);
          if(matrix_index.empty())
            continue;
          SDPA_Matrix_Entry input;
          input.matrix_index = parse_index(matrix_index);
          input.block_index = parse_index(next_word(rest));
          input.i = parse_index(next_word(rest));
          input.j = parse_index(next_word(rest));
          const auto value = next_word(rest);
          SDPB_ASSERT(next_word(rest).empty(),
                      "Expected five words: matrix, block, i, j, value");
          Result_Matrix_Entry entry(std::move(input), block_structure);
          if(!should_parse_block(entry.sdp_block_index))
            continue;
          entry.value = parse_BigFloat(value);
          result.push_back(std::move(entry));
        }
      catch(const std::exception &e)
        {
          SDPB_RUNTIME_ERROR("Invalid entry of a sparse matrix: \"", line,
                             "\":\n", e.what());
        }
    }
  return result;
}

// Accept the entries in the order of the file. One thread reads the text,
// and all threads convert it, which takes much longer.
template <class IStream>
void read_sparse_matrices(
  IStream &is, const SDPA_Block_Structure &block_structure,
  const std::function<bool(size_t block_index)> &should_parse_block,
  const std::function<void(Result_Matrix_Entry &&)> &accept)
{
  // Characters read at once, and those of a task for one thread
  constexpr size_t batch_size = 1 << 24, piece_size = 1 << 16;
  std::string text;
  while(is.good())
    {
      // The text starts with the last line of the previous batch,
      // which may be incomplete.
      const size_t old_size = text.size();
      text.resize(old_size + batch_size);
      is.read(text.data() + old_size, batch_size);
      text.resize(old_size + is.gcount());
      // Ends of pieces, each after a whole line
      std::vector<size_t> ends{0};
      const auto end_of_lines = is.good() ? text.rfind('\n') + 1 : text.size();
      while(ends.back() < end_of_lines)
        {
          const auto newline = text.find(
            '\n', std::min(ends.back() + piece_size, end_of_lines) - 1);
          ends.push_back(std::min(newline, end_of_lines - 1) + 1);
        }

      // Each task writes its own element.
      std::vector<std::vector<Result_Matrix_Entry>> pieces(ends.size() - 1);
      parallel_for(pieces.size(), [&](const size_t piece) {
        const size_t begin = ends.at(piece);
        pieces.at(piece) = parse_sparse_entries(
          std::string_view(text).substr(begin, ends.at(piece + 1) - begin),
          block_structure, should_parse_block);
      });
      for(auto &piece : pieces)
        for(auto &entry : piece)
          accept(std::move(entry));
      text.erase(0, end_of_lines);
    }
}

// The entry of the upper triangle at the same position
Sparse_Entry to_upper_entry(Result_Matrix_Entry &&entry)
{
  return {int64_t(std::min(entry.i, entry.j)),
          int64_t(std::max(entry.i, entry.j)), std::move(entry.value)};
}

// Dense input is row-major, so F already has the transpose of an entry of the
// lower triangle, unless it is zero. They are compared at the input precision.
void require_symmetry(const Constraint_Matrix &F,
                      const Result_Matrix_Entry &lower)
{
  const auto position = std::make_pair(int64_t(lower.j), int64_t(lower.i));
  const auto it = std::lower_bound(
    F.begin(), F.end(), position, [](const auto &e, const auto &p) {
      return std::make_pair(e.row, e.column) < p;
    });
  const bool found = it != F.end() && it->row == position.first
                     && it->column == position.second;
  SDPB_ASSERT(found ? it->value == lower.value : !lower.value.Sign(),
              "Asymmetric SDPA input", SDPB_DEBUG_STRING(lower.vector_index),
              SDPB_DEBUG_STRING(lower.i), SDPB_DEBUG_STRING(lower.j));
}

// Append the nonzero entries of the upper triangles, in the order of rows and
// columns. find_matrix() returns the matrix of an entry, or none if its block
// is not needed.
template <class IStream>
void read_dense_matrices(
  IStream &is, const SDPA_Block_Structure &block_structure,
  const std::function<Constraint_Matrix *(const Result_Matrix_Entry &)>
    &find_matrix)
{
  const auto accept = [&](Result_Matrix_Entry &&entry) {
    auto *F = find_matrix(entry);
    if(F == nullptr)
      return;
    if(entry.i > entry.j)
      require_symmetry(*F, entry);
    else if(entry.value.Sign())
      F->push_back(to_upper_entry(std::move(entry)));
  };
  // 0..m
  for(size_t matrix_index = 0; matrix_index <= block_structure.m_dim;
      ++matrix_index)
    {
      // 1..nblocks
      for(size_t block_index = 1;
          block_index <= block_structure.input_block_sizes.size();
          ++block_index)
        {
          const int sdpa_block_size
            = block_structure.input_block_sizes.at(block_index - 1);
          SDPB_ASSERT(sdpa_block_size != 0);
          try
            {
              if(sdpa_block_size > 0)
                {
                  // Parse dense matrix
                  const size_t size = sdpa_block_size;
                  for(size_t i = 1; i <= size; ++i)
                    for(size_t j = 1; j <= size; ++j)
                      {
                        SDPA_Matrix_Entry sdpa_entry;
                        sdpa_entry.block_index = block_index;
                        sdpa_entry.matrix_index = matrix_index;
                        sdpa_entry.i = i;
                        sdpa_entry.j = j;
                        sdpa_entry.value = read_number<BigFloat>(is, true);
                        accept({std::move(sdpa_entry), block_structure});
                      }
                }
              else
                {
                  // Parse diagonal matrix entries
                  const size_t size = -sdpa_block_size;
                  for(size_t i = 1; i <= size; ++i)
                    {
                      SDPA_Matrix_Entry sdpa_entry;
                      sdpa_entry.block_index = block_index;
                      sdpa_entry.matrix_index = matrix_index;
                      sdpa_entry.i = i;
                      sdpa_entry.j = i;
                      sdpa_entry.value = read_number<BigFloat>(is, true);
                      accept({std::move(sdpa_entry), block_structure});
                    }
                }
            }
          catch(const std::exception &e)
            {
              SDPB_RUNTIME_ERROR("Error when parsing dense SDPA matrix: ",
                                 SDPB_DEBUG_STRING(matrix_index),
                                 SDPB_DEBUG_STRING(block_index),
                                 SDPB_DEBUG_STRING(sdpa_block_size), ":\n",
                                 e.what());
            }
        }
    }
}

// The entries of a sparse file in the order of rows and columns, without zeros.
// If a position comes several times, its last value counts, also if it is zero:
// as if the entries were assigned to a dense matrix.
void keep_last_values_then_drop_zeros(Constraint_Matrix &F)
{
  std::stable_sort(F.begin(), F.end(), [](const auto &a, const auto &b) {
    return std::tie(a.row, a.column) < std::tie(b.row, b.column);
  });
  size_t kept = 0;
  for(size_t k = 0; k < F.size(); ++k)
    {
      const auto &e = F.at(k);
      if(k + 1 < F.size() && e.row == F.at(k + 1).row
         && e.column == F.at(k + 1).column)
        continue;
      if(e.value.Sign())
        {
          if(k != kept)
            F.at(kept) = e;
          ++kept;
        }
    }
  F.resize(kept);
}
}

// Read .dat-s input used in SDPA
// See format description e.g. in https://github.com/vsdp/SDPLIB
// Read only block structure, do not read objective and SDP matrices.
template <class IStream>
SDPA_Block_Structure
read_block_structure(IStream &is, BigFloat &objective_const)
{
  read_comments(is, objective_const);

  // m (from SDPA formulation) is equal to N (in SDPB formulation 2.2 or 3.1)
  const size_t m = read_m(is);

  // Number of SDP blocks
  const size_t num_blocks = read_nblocks(is);
  SDPB_ASSERT(m > 0 && m <= INT_MAX && num_blocks > 0 && num_blocks <= INT_MAX,
              SDPB_DEBUG_STRING(m), SDPB_DEBUG_STRING(num_blocks));

  const auto block_sizes = read_block_sizes(is, num_blocks);
  SDPB_ASSERT_EQUAL(num_blocks, block_sizes.size());
  return SDPA_Block_Structure(m, num_blocks, block_sizes);
}

// Read .dat-s input used in SDPA
// See format description e.g. in https://github.com/vsdp/SDPLIB
template <class IStream>
SDPA_File_Parse_Result
read_sdpa(IStream &is, const SDPA_File_Type file_type,
          const std::function<bool(size_t block_index)> &should_parse_block)
{
  SDPA_File_Parse_Result result;
  const SDPA_Block_Structure block_structure
    = read_block_structure(is, result.objective_const);

  result.c_objective = read_c(is, block_structure.m_dim);
  SDPB_ASSERT_EQUAL(block_structure.m_dim, result.c_objective.size());

  for(size_t index = 0; index < block_structure.num_solver_blocks; ++index)
    if(should_parse_block(index))
      result.parsed_blocks.try_emplace(index, block_structure.m_dim + 1);

  const auto find_matrix
    = [&](const Result_Matrix_Entry &entry) -> Constraint_Matrix * {
    const auto block = result.parsed_blocks.find(entry.sdp_block_index);
    if(block == result.parsed_blocks.end())
      return nullptr;
    return &block->second.at(entry.vector_index);
  };
  if(file_type == SDPA_File_Type::sparse)
    read_sparse_matrices(is, block_structure, should_parse_block,
                         [&](Result_Matrix_Entry &&entry) {
                           if(auto *F = find_matrix(entry))
                             F->push_back(to_upper_entry(std::move(entry)));
                         });
  else
    read_dense_matrices(is, block_structure, find_matrix);

  skip_ws(is, true);
  if(!is.eof())
    {
      std::string line;
      const auto pos = is.tellg();
      std::getline(is, line);
      SDPB_RUNTIME_ERROR("Unexpected data at the end of file, position: ", pos,
                         ", next line: ", line);
    }

  for(auto &[index, matrices] : result.parsed_blocks)
    parallel_for(matrices.size(), [&F_of_block = matrices,
                                   file_type](const size_t matrix_index) {
      auto &F = F_of_block.at(matrix_index);
      if(file_type == SDPA_File_Type::sparse)
        keep_last_values_then_drop_zeros(F);
      F.shrink_to_fit();
    });
  return result;
}

template <class TResult>
TResult read_sdpa_file(
  const std::filesystem::path &input_file,
  const std::function<TResult(boost::iostreams::filtering_istream &,
                              const SDPA_File_Type &)> &read_sdpa_stream)
{
  auto extension = input_file.extension().string();
  bool is_gzip = false;

  const auto path = input_file.string();

  if(extension == ".gz")
    {
      is_gzip = true;
      extension = fs::path(input_file).replace_extension("").extension();
    }

  const SDPA_File_Type file_type = [&] {
    if(extension == ".dat-s")
      return SDPA_File_Type::sparse;
    if(extension == ".dat")
      return SDPA_File_Type::dense;
    SDPB_RUNTIME_ERROR(
      "Unknown SDPA file type, expected .dat, .dat-s, .dat.gz, "
      "or .dat-s.gz: ",
      input_file);
  }();

  boost::iostreams::filtering_istream is;
  if(is_gzip)
    {
      is.push(boost::iostreams::gzip_decompressor());
      is.push(boost::iostreams::file_source(
        input_file, std::ios_base::in | std::ios_base::binary));
    }
  else
    {
      is.push(boost::iostreams::file_source(input_file));
    }

  SDPB_ASSERT(is.good(), "Could not open ", input_file);
  is.exceptions(std::ios::badbit);
  try
    {
      return read_sdpa_stream(is, file_type);
    }
  catch(const std::exception &e)
    {
      SDPB_RUNTIME_ERROR("Reading ", input_file, ": ", e.what());
    }
}

SDPA_Block_Structure
read_block_structure(const std::filesystem::path &input_file)
{
  const auto f = std::function(
    [](boost::iostreams::filtering_istream &is, const SDPA_File_Type &) {
      BigFloat objective_const;
      return read_block_structure(is, objective_const);
    });
  return read_sdpa_file(input_file, f);
}

SDPA_File_Parse_Result
read_sdpa(const std::filesystem::path &input_file,
          const std::function<bool(size_t block_index)> &should_parse_block)
{
  const auto f = std::function(
    [&should_parse_block](boost::iostreams::filtering_istream &is,
                          const SDPA_File_Type &file_type) {
      return read_sdpa(is, file_type, should_parse_block);
    });
  return read_sdpa_file(input_file, f);
}
}
}
