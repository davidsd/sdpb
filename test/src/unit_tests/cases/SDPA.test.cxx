#include "sdpb/sdpa_solve/Constraint_Matrix.hxx"
#include "sdpb/sdpa_solve/SDP_Solver/run/constraint_matrix_weighted_sum.hxx"
#include "sdpb/sdpa_solve/SDP_Solver/run/step/compute_S.hxx"
#include "sdpb/sdpa_solve/parse_sdpa/parse_sdpa.hxx"

#include <boost/iostreams/device/back_inserter.hpp>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <catch2/catch_amalgamated.hpp>
#include <unistd.h>

#include <filesystem>
#include <fstream>
#include <map>
#include <tuple>

namespace Sdpb::Sdpa
{
// Known non-diagonal triangular factors. Check against forward
// substitution on dense F followed by a dense right product.
TEST_CASE("SDPA transformed constraints", "[matrix]")
{
  constexpr int n = 5;
  Matrix L(n, n), L_Y(n, n), X(n, n);
  Zero(L);
  Zero(L_Y);
  for(int i = 0; i < n; ++i)
    for(int j = 0; j <= i; ++j)
      {
        L.Set(i, j, i == j ? i + 2 : j - 2);
        L_Y.Set(i, j, i == j ? 7 - i : i + j);
      }
  Gemm(Orientation::NORMAL, Orientation::TRANSPOSE, 1, L, L, 0, X);
  const Cholesky_Factor factor(
    X, Cholesky_Factor::Prepare::solves_and_step_length);
  Constraint_Matrix dense;
  for(int i = 0; i < n; ++i)
    for(int j = i; j < n; ++j)
      dense.push_back({i, j, 1 + i + j});
  const std::vector<Constraint_Matrix> cases{
    {}, {{2, 2, -8}}, {{0, 3, 7}, {3, 3, -4}}, dense};
  for(const auto &F : cases)
    {
      const auto P = initialize_P_column(factor, F, L_Y);
      std::vector<std::vector<BigFloat>> T(n, std::vector<BigFloat>(n));
      for(const auto &[r, c, value] : F)
        T.at(r).at(c) = T.at(c).at(r) = value;
      for(int i = 0; i < n; ++i)
        for(int j = 0; j < n; ++j)
          {
            auto &x = T.at(i).at(j);
            for(int k = 0; k < i; ++k)
              x -= L.Get(i, k) * T.at(k).at(j);
            x /= L.Get(i, i);
          }
      for(int j = 0; j < n; ++j)
        for(int i = 0; i < n; ++i)
          {
            BigFloat x(0);
            for(int k = 0; k < n; ++k)
              x += T.at(i).at(k) * L_Y.Get(k, j);
            CAPTURE(i, j, F.size(), x, P.Get(i, j));
            REQUIRE(Abs(P.Get(i, j) - x) < 1024 * limits::Epsilon<BigFloat>());
          }
    }
  REQUIRE_THROWS(initialize_P_column(factor, {{1, n, 1}}, L_Y));
}

// A residue conversion of F before multiplying by L_Y used to discard
// a term as large as the one retained.
TEST_CASE("SDPA columns of different scales", "[matrix]")
{
  Matrix X(4, 4), L_Y(4, 4);
  Zero(X);
  for(int i = 0; i < 4; ++i)
    X.Set(i, i, 1);
  L_Y = X;
  BigFloat a(1);
  a.gmp_float <<= 2 * gmp::Precision();
  L_Y.Set(0, 0, a);
  const Cholesky_Factor factor(
    X, Cholesky_Factor::Prepare::solves_and_step_length);
  const auto P
    = initialize_P_column(factor, {{0, 0, 1}, {0, 1, a}, {1, 1, a * a}}, L_Y);
  // Compare at the norm of the column used in the Gram product.
  // Its small component a is below working precision relative to a^2.
  const BigFloat expected = 2 * (a * a + a * a * a * a);
  REQUIRE(Abs(Dotu(P, P) / expected - 1) < 1024 * limits::Epsilon<BigFloat>());
  for(int j = 0; j < 2; ++j)
    REQUIRE(P.Get(1, j) == a * a);
}
}

namespace Sdpb::Sdpa
{
TEST_CASE("SDPA weighted sum of symmetric constraints", "[matrix]")
{
  const std::vector<Constraint_Matrix> constraints{
    {{0, 0, 1}, {0, 3, 2}, {2, 2, -1}}, {}, {{0, 3, 3}, {3, 3, 4}}};
  Matrix x(3, 1), result(4, 4);
  x.Set(0, 0, 3);
  x.Set(1, 0, 17);
  x.Set(2, 0, -2);
  result.Set(1, 1, 5);
  constraint_matrix_weighted_sum(constraints, x, result);
  // The two off-diagonal contributions cancel in both triangles.
  for(int i = 0; i < 4; ++i)
    for(int j = 0; j < 4; ++j)
      {
        CAPTURE(i, j);
        const int diagonal[] = {3, 0, -3, -8};
        REQUIRE(result.Get(i, j) == BigFloat(i == j ? diagonal[i] : 0));
      }
}

// Two blocks of a problem with six variables. Some F_p have an entry and
// others have all, and one is zero on the first block.
TEST_CASE("The two ways to form S agree", "[matrix]")
{
  constexpr int num_variables = 6;
  const std::vector<size_t> sizes{5, 8};
  Block_Diagonal_Matrix X(sizes, {0, 1}), Y(sizes, {0, 1});
  std::vector<std::vector<Constraint_Matrix>> blocks_F(2);
  const auto number = [](int i, int j, int k) {
    return BigFloat((7 * i + 5 * j + 11 * k + i * j * (k + 1)) % 13 - 6) / 3;
  };
  for(int b = 0; b < 2; ++b)
    {
      const int n = sizes.at(b);
      Matrix A(n, n);
      for(auto *M : {&X, &Y})
        {
          for(int i = 0; i < n; ++i)
            for(int j = 0; j < n; ++j)
              A.Set(i, j, number(i, j, M == &X ? 1 : 2));
          auto &block = M->blocks.at(b);
          Gemm(Orientation::NORMAL, Orientation::TRANSPOSE, 1, A, A, 0, block);
          for(int i = 0; i < n; ++i)
            block.Set(i, i, block.Get(i, i) + 1);
        }
      for(int p = 0; p < num_variables; ++p)
        {
          auto &F = blocks_F.at(b).emplace_back();
          if(b == 0 && p == 3)
            continue;
          if(p % 2 == 0)
            {
              F.push_back({p / 2, p / 2 + b, p + 1});
              continue;
            }
          for(int i = 0; i < n; ++i)
            for(int j = i; j < n; ++j)
              F.push_back({i, j, number(i, j, p + 3)});
        }
    }
  Block_Diagonal_Cholesky X_cholesky, Y_cholesky;
  cholesky_decomposition(X, Cholesky_Factor::Prepare::solves_and_step_length,
                         X_cholesky, {0, 1}, "X",
                         Precision_Failure_Reason::cholesky_X);
  cholesky_decomposition(Y, Cholesky_Factor::Prepare::step_length, Y_cholesky,
                         {0, 1}, "Y", Precision_Failure_Reason::cholesky_Y);
  Matrix one(num_variables, num_variables);
  Zero(one);
  for(int p = 0; p < num_variables; ++p)
    one.Set(p, p, 1);
  const auto inverse_of_S
    = [&](const S_Method &s_method,
          const std::optional<Schur_Precision> &precision = std::nullopt) {
        Timers timers;
        Q_Cholesky S(num_variables, mpi::COMM_SELF);
        compute_S(blocks_F, std::nullopt, X, Y, X_cholesky, Y_cholesky,
                  s_method, S, timers, precision);
        S.cholesky();
        if(precision)
          REQUIRE(S.num_bits() == precision->factor_bits);
        return S.solve(one);
      };
  const auto from_P
    = inverse_of_S(Q_Cholesky::P_Memory_Limits{num_variables, 0});
  const auto from_nonzeros = inverse_of_S(From_Nonzeros_Of_F{num_variables});
  // Force column ranges as well as short products. Compare both solves
  // with the original one at full precision.
  const Schur_Precision precision{71, 95};
  const auto short_P
    = inverse_of_S(Q_Cholesky::P_Memory_Limits{2, 0}, precision);
  const auto short_traces
    = inverse_of_S(From_Nonzeros_Of_F{num_variables}, precision);
  BigFloat largest(0);
  for(int p = 0; p < num_variables; ++p)
    largest = Max(largest, from_P.Get(p, p));
  for(int p = 0; p < num_variables; ++p)
    for(int q = 0; q < num_variables; ++q)
      {
        CAPTURE(p, q, from_P.Get(p, q), from_nonzeros.Get(p, q));
        for(const auto *short_solve : {&short_P, &short_traces})
          {
            CAPTURE(short_solve->Get(p, q));
            REQUIRE(Abs(from_P.Get(p, q) - short_solve->Get(p, q))
                    < BigFloat("1e-16") * largest);
          }
        REQUIRE(Abs(from_P.Get(p, q) - from_nonzeros.Get(p, q))
                < (1 << 20) * limits::Epsilon<BigFloat>() * largest);
      }
}

// All processes of the test share a block. Each F_p has an entry of its own.
TEST_CASE("Several processes form S of one block", "[matrix]")
{
  constexpr int n = 15, num_variables = n * (n + 1) / 2;
  const auto comm = mpi::COMM_WORLD;
  std::vector<Constraint_Matrix> F;
  for(int j = 0; j < n; ++j)
    for(int i = 0; i <= j; ++i)
      F.push_back({{i, j, BigFloat(i + j + 1) / 3}});
  const auto inverse_of_S = [&](const mpi::Comm &processes,
                                const std::optional<Block_Sharers> &sharers) {
    const bool is_owner = processes.Rank() == 0;
    std::vector<size_t> indices;
    std::vector<std::vector<Constraint_Matrix>> blocks_F;
    if(is_owner)
      {
        indices.push_back(0);
        blocks_F.push_back(F);
      }
    Block_Diagonal_Matrix X({n}, indices), Y({n}, indices);
    if(is_owner)
      for(int i = 0; i < n; ++i)
        for(int j = 0; j < n; ++j)
          {
            X.blocks.at(0).Set(
              i, j, i == j ? BigFloat(3) : BigFloat(1) / (i + j + 1));
            Y.blocks.at(0).Set(i, j, i == j ? i + 2 : 1);
          }
    Block_Diagonal_Cholesky X_cholesky, Y_cholesky;
    cholesky_decomposition(X, Cholesky_Factor::Prepare::solves_and_step_length,
                           X_cholesky, indices, "X",
                           Precision_Failure_Reason::cholesky_X);
    cholesky_decomposition(Y, Cholesky_Factor::Prepare::step_length,
                           Y_cholesky, indices, "Y",
                           Precision_Failure_Reason::cholesky_Y);
    Timers timers;
    Q_Cholesky S(num_variables, processes);
    compute_S(blocks_F, sharers, X, Y, X_cholesky, Y_cholesky,
              From_Nonzeros_Of_F{sharers ? 64 : num_variables}, S, timers);
    S.cholesky();
    // solve() adds up the right-hand sides of the processes.
    Matrix one(num_variables, num_variables);
    Zero(one);
    if(is_owner)
      for(int p = 0; p < num_variables; ++p)
        one.Set(p, p, 1);
    return S.solve(one);
  };
  const auto alone = inverse_of_S(mpi::COMM_SELF, std::nullopt);
  std::optional<std::vector<Constraint_Matrix>> shared_block_F;
  if(comm.Rank() != 0)
    shared_block_F = F;
  const auto together
    = inverse_of_S(comm, Block_Sharers{comm, shared_block_F});
  for(int p = 0; p < num_variables; ++p)
    for(int q = 0; q < num_variables; ++q)
      {
        CAPTURE(p, q);
        REQUIRE(alone.Get(p, q) == together.Get(p, q));
      }
}

TEST_CASE("SDPA mode forms S from the nonzeros of F if this is faster",
          "[matrix]")
{
  constexpr int n = 20;
  const Block_Diagonal_Matrix Y({n}, {0});
  Constraint_Matrix sparse{{0, 1, 1}, {2, 2, 1}}, dense;
  for(int i = 0; i < n; ++i)
    for(int j = i; j < n; ++j)
      dense.push_back({i, j, 1});
  REQUIRE(prefer_nonzeros_of_F({{sparse, sparse, sparse}}, Y));
  // A sum over a symmetric matrix has half as many terms as one of P^T P.
  REQUIRE(prefer_nonzeros_of_F({{dense, dense, dense}}, Y));
  // Without any constraint both ways take no time.
  REQUIRE_FALSE(prefer_nonzeros_of_F({{{}, {}, {}}}, Y));
  std::vector<Constraint_Matrix> one_dense(100, sparse);
  one_dense.at(50) = dense;
  REQUIRE(prefer_nonzeros_of_F({one_dense}, Y));
}
}

namespace Sdpb::Sdpa
{
namespace
{
// A new folder, removed at the end
struct Temporary_Folder
{
  std::string path
    = (std::filesystem::temp_directory_path() / "sdpb-sdpa-XXXXXX").string();

  Temporary_Folder() { REQUIRE(mkdtemp(path.data()) != nullptr); }
  Temporary_Folder(const Temporary_Folder &) = delete;
  Temporary_Folder &operator=(const Temporary_Folder &) = delete;
  ~Temporary_Folder()
  {
    std::error_code ignored;
    std::filesystem::remove_all(path, ignored);
  }
};

std::string compress(const std::string &text)
{
  namespace io = boost::iostreams;
  std::string result;
  {
    io::filtering_ostream os;
    os.push(io::gzip_compressor());
    os.push(io::back_inserter(result));
    os << text;
  }
  return result;
}

// Write a file and read the blocks for which should_parse_block is true.
SDPA_File_Parse_Result read_file(
  const std::string &content, const std::string &extension,
  const std::function<bool(size_t)> &should_parse_block
  = [](size_t) { return true; })
{
  const Temporary_Folder folder;
  const auto path = std::filesystem::path(folder.path) / ("test" + extension);
  std::ofstream os(path, std::ios::binary);
  os << content;
  os.close();
  REQUIRE(os.good());
  REQUIRE(std::filesystem::file_size(path) == content.size());
  return read_sdpa(path, should_parse_block);
}
}

// Spaces make the file longer than the parts in which it is read, and some
// lines longer than the text that a thread gets.
TEST_CASE("Read a long sparse SDPA file", "[sdpa]")
{
  constexpr int num_variables = 6, n = 9, num_diagonal = 3;
  using Position = std::tuple<size_t, size_t, int64_t, int64_t>;
  std::map<Position, BigFloat> expected;
  const std::string end_of_line = GENERATE("\n", "\r\n");
  std::string text = "\"A comment" + end_of_line + "6 = m" + end_of_line
                     + "2 = nblocks" + end_of_line + "(9, -3)" + end_of_line
                     + "{1, 2, 3, 4, 5, 6.5}" + end_of_line;
  size_t count = 0;
  const auto append = [&](const int matrix, const int block, const int i,
                          const int j, const std::string &value) {
    text += std::to_string(matrix) + " " + std::to_string(block) + "\t"
            + std::to_string(i) + std::string(1 + 7919 * count % 300000, ' ')
            + std::to_string(j) + " " + value + end_of_line;
    if(++count % 10 == 0)
      text += end_of_line;
    // The solver has a block for each element of a diagonal block. The last
    // entry at a position counts.
    const Position position
      = block == 1
          ? Position(0, matrix, std::min(i, j) - 1, std::max(i, j) - 1)
          : Position(i, matrix, 0, 0);
    expected[position]
      = BigFloat(value.at(0) == '+' ? value.substr(1) : value);
  };
  for(int matrix = num_variables; matrix >= 0; --matrix)
    {
      for(int i = 1; i <= n; ++i)
        for(int j = i; j <= n; ++j)
          if((i + j + matrix) % 3 != 0)
            append(matrix, 1, (i + j) % 2 ? i : j, (i + j) % 2 ? j : i,
                   std::to_string(100 * i + j) + ".1e-"
                     + std::to_string(matrix));
      append(matrix, 2, 1 + matrix % num_diagonal, 1 + matrix % num_diagonal,
             "-0.3333333333333333333333333333333333333333333333333333333333");
    }
  append(1, 1, 1, 1, "+17.25");
  append(1, 1, 1, 4, "0");
  append(1, 1, 5, 4, "3E+2");
  REQUIRE(text.size() > (size_t(1) << 24));

  const std::string extension = GENERATE(".dat-s", ".dat-s.gz");
  const bool with_end = GENERATE(true, false);
  if(!with_end)
    text.resize(text.size() - end_of_line.size());
  const auto is_mine = [](const size_t block) { return block != 2; };
  const auto result = read_file(extension == ".dat-s" ? text : compress(text),
                                extension, is_mine);

  REQUIRE(result.c_objective.size() == num_variables);
  REQUIRE(result.c_objective.at(5) == BigFloat("6.5"));
  REQUIRE(result.parsed_blocks.size() == num_diagonal);
  std::map<Position, BigFloat> found;
  for(const auto &[block, matrices] : result.parsed_blocks)
    {
      REQUIRE(is_mine(block));
      REQUIRE(matrices.size() == num_variables + 1);
      for(size_t matrix = 0; matrix < matrices.size(); ++matrix)
        {
          const auto &F = matrices.at(matrix);
          for(size_t k = 0; k < F.size(); ++k)
            {
              const auto &e = F.at(k);
              if(k > 0)
                REQUIRE(std::tie(F.at(k - 1).row, F.at(k - 1).column)
                        < std::tie(e.row, e.column));
              found[{block, matrix, e.row, e.column}] = e.value;
            }
        }
    }
  for(auto it = expected.begin(); it != expected.end();)
    it = it->second.Sign() && is_mine(std::get<0>(it->first))
           ? std::next(it)
           : expected.erase(it);
  REQUIRE(found == expected);
}

TEST_CASE("Invalid entries of a sparse SDPA file", "[sdpa]")
{
  const std::string head = "2\n2\n3 -2\n1 1\n0 1 1 1 1\n",
                    tail = "\n2 1 1 1 1\n";
  const std::string valid
    = GENERATE("1 1 2 3 4", "+1 +1 +2 +3 +4", " 1 1 2 3 .4E1 ");
  REQUIRE(
    read_file(head + valid + tail, ".dat-s").parsed_blocks.at(0).at(1).at(0).value
    == BigFloat(4));
  const std::string line = GENERATE(
    "1 1 2 3", "1 1 2 3 4 5", "1 1 2x 3 4", "1 1 2 3 4x", "1 1 2 3 +-4",
    "-1 1 2 3 4", "3 1 2 3 4", "1 0 2 3 4", "1 3 2 3 4", "1 1 0 3 4",
    "1 1 2 4 4", "1 2 1 2 4", "1 1 2.0 3 4", "1 1 2 3 nan", "1 1 2 3 4@1",
    "1 1 2 3 4}", "1,1,2,3,4", "+-1 1 2 3 4", "++1 1 2 3 4");
  REQUIRE_THROWS_WITH(read_file(head + line + tail, ".dat-s"),
                      Catch::Matchers::ContainsSubstring("\"" + line + "\""));
  // The error ends at the zero byte.
  REQUIRE_THROWS_WITH(
    read_file(head + "1 1 2 3 4" + '\0' + "e-5" + tail, ".dat-s"),
    Catch::Matchers::ContainsSubstring("\"1 1 2 3 4"));
}

TEST_CASE("A truncated compressed SDPA file is an error", "[sdpa]")
{
  std::string text = "1\n1\n40\n1\n";
  for(int i = 1; i <= 40; ++i)
    for(int j = i; j <= 40; ++j)
      text += "1 1 " + std::to_string(i) + " " + std::to_string(j) + " "
              + std::to_string(i * 7919 % 101 + j * j) + "\n";
  const auto compressed = compress(text);
  REQUIRE_NOTHROW(read_file(compressed, ".dat-s.gz"));
  const auto truncated = compressed.substr(0, compressed.size() / 2);
  REQUIRE_THROWS(read_file(truncated, ".dat-s.gz"));
}
}
