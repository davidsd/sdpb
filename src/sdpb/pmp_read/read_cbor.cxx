#include "read_cbor.hxx"
#include "read_json/Json_PMP_Parser.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <rapidjson/encodings.h>
#include <rapidjson/memorystream.h>
#include <set>
#include <cstdint>
#include <fstream>
#include <limits>
#include <utility>

namespace Sdpb
{
namespace
{
// Only the definite-length items used in docs/CBOR_parts.md. Keep the
// stream's buffer and one mantissa, even for files of several GB.
class Cbor_Reader
{
  std::ifstream input;
  uintmax_t length = 0, remaining = 0;
  std::string current_field = "header";
  uint64_t precision;
  std::vector<unsigned char> bytes;
  mpz_class mantissa;
  mpf_class exact;

  enum class Major
  {
    positive = 0,
    negative = 1,
    binary = 2,
    text = 3,
    array = 4,
    map = 5,
    tag = 6
  };

  unsigned char read_byte()
  {
    SDPB_ASSERT(remaining, "Truncated CBOR item");
    --remaining;
    return input.get();
  }

  uint64_t read_head(const Major type)
  {
    const auto initial = read_byte();
    SDPB_ASSERT(initial >> 5 == static_cast<int>(type), "Wrong CBOR type");
    const int length = initial & 31;
    if(length < 24)
      return length;
    SDPB_ASSERT(length <= 27, "Expected definite CBOR length");
    uint64_t result = 0;
    for(int i = 0; i < (1 << (length - 24)); ++i)
      result = (result << 8) | read_byte();
    return result;
  }

  rapidjson::SizeType read_size(const Major type)
  {
    const auto count = read_head(type);
    SDPB_ASSERT(count <= remaining
                  && count <= std::numeric_limits<rapidjson::SizeType>::max(),
                "Invalid CBOR size ", count, " with ", remaining,
                " bytes left");
    return count;
  }

  void read_array_header(const size_t expected)
  {
    const auto count = read_size(Major::array);
    SDPB_ASSERT_EQUAL(count, expected, "CBOR array length");
  }

  std::string read_text()
  {
    const auto length = read_size(Major::text);
    std::string result(length, '\0');
    input.read(result.data(), length);
    remaining -= length;
    rapidjson::MemoryStream stream(result.data(), result.size());
    while(stream.Tell() < length)
      {
        unsigned codepoint;
        SDPB_ASSERT(rapidjson::UTF8<>::Decode(stream, &codepoint),
                    "Invalid UTF-8 in CBOR text");
      }
    return result;
  }

  // Put m in mantissa and return e, for m * 2^e. CBOR stores a negative
  // integer n as -1-n, including when the magnitude needs more than 64 bits.
  int64_t read_mantissa_and_return_exponent()
  {
    if(input.peek() == 0)
      {
        read_byte();
        mantissa = 0;
        return 0;
      }
    SDPB_ASSERT(read_head(Major::tag) == 5, "Expected a CBOR bigfloat");
    read_array_header(2);
    const bool negative = (input.peek() >> 5) == 1;
    const auto magnitude
      = read_head(negative ? Major::negative : Major::positive);
    SDPB_ASSERT(magnitude <= INT32_MAX, "CBOR exponent out of range");
    const auto exponent = static_cast<int64_t>(magnitude);
    const auto type = static_cast<Major>(input.peek() >> 5);
    if(type == Major::tag)
      {
        const auto tag = read_head(Major::tag);
        SDPB_ASSERT(tag == 2 || tag == 3, "Expected CBOR bignum");
        const auto count = read_size(Major::binary);
        SDPB_ASSERT(count <= (precision + 7) / 8, "Oversized CBOR mantissa");
        bytes.resize(count);
        input.read(reinterpret_cast<char *>(bytes.data()), count);
        remaining -= count;
        mpz_import(mantissa.get_mpz_t(), count, 1, 1, 1, 0, bytes.data());
        if(tag == 3)
          mantissa = ~mantissa;
      }
    else
      {
        SDPB_ASSERT(type == Major::positive || type == Major::negative,
                    "Expected integer mantissa");
        const auto value = read_head(type);
        mpz_import(mantissa.get_mpz_t(), 1, 1, sizeof(value), 0, 0, &value);
        if(type == Major::negative)
          mantissa = ~mantissa;
      }
    SDPB_ASSERT(mantissa != 0 && bits() <= precision,
                "Zero mantissa or more bits than the file precision");
    return negative ? -1 - exponent : exponent;
  }

  [[nodiscard]] size_t bits() const
  {
    return mpz_sizeinbase(mantissa.get_mpz_t(), 2);
  }

  mpf_srcptr read_number()
  {
    const auto exponent = read_mantissa_and_return_exponent();
    // Shift before truncating to GMP's conversion precision. The low bits
    // GMP keeps beyond that precision depend on the alignment of the limbs.
    if(bits() > exact.get_prec())
      exact.set_prec(bits());
    mpf_set_z(exact.get_mpf_t(), mantissa.get_mpz_t());
    if(exponent < 0)
      mpf_div_2exp(exact.get_mpf_t(), exact.get_mpf_t(), -exponent);
    else
      mpf_mul_2exp(exact.get_mpf_t(), exact.get_mpf_t(), exponent);
    return exact.get_mpf_t();
  }

  // The JSON handlers already know the field names, array shapes and which
  // matrices this rank owns. Forward the events without building a tree.
  void item(Abstract_Json_Reader_Handler &parser, const std::string &field)
  {
    const auto type = static_cast<Major>(input.peek() >> 5);
    if(type == Major::array)
      {
        const auto count = read_size(type);
        SDPB_ASSERT(parser.StartArray());
        for(size_t i = 0; i < count; ++i)
          item(parser, field);
        SDPB_ASSERT(parser.EndArray(count));
      }
    else if(type == Major::map)
      {
        const auto count = read_size(type);
        SDPB_ASSERT(parser.StartObject());
        std::set<std::string> keys;
        for(size_t i = 0; i < count; ++i)
          {
            const auto key = read_text();
            current_field = key;
            SDPB_ASSERT(keys.insert(key).second, "Duplicate CBOR key ", key);
            SDPB_ASSERT(parser.Key(key.data(), key.size(), true));
            item(parser, key);
          }
        if(field == "PositiveMatrixWithPrefactorArray")
          SDPB_ASSERT(keys.count("polynomials") + keys.count("sampledValues")
                        == 1,
                      "Expected exactly one of polynomials and sampledValues");
        if(field == "prefactor" || field == "reducedPrefactor"
           || field == "DampedRational")
          SDPB_ASSERT(keys.count("base") && keys.count("constant")
                        && keys.count("poles"),
                      "Incomplete ", field);
        SDPB_ASSERT(parser.EndObject(count));
      }
    else if(field == "label" || field == "polynomialBasis"
            || field == "interval" || field == "samplePoints")
      {
        const auto value = read_text();
        if(field == "interval" || field == "samplePoints")
          SDPB_ASSERT(value != "inf" && value != "-inf"
                        && value.find('\0') == std::string::npos,
                      "Invalid coordinate in ", field);
        SDPB_ASSERT(parser.String(value.data(), value.size(), true));
      }
    else if(field == "maxNumPoles" || field == "numSamplePoints")
      {
        SDPB_ASSERT(type == Major::positive || type == Major::negative,
                    "Expected CBOR integer");
        const auto magnitude = read_head(type);
        SDPB_ASSERT(magnitude <= INT64_MAX, "CBOR integer out of range");
        const auto n = static_cast<int64_t>(magnitude);
        SDPB_ASSERT(parser.Int64(type == Major::negative ? -1 - n : n));
      }
    else
      SDPB_ASSERT(parser.binary_number(read_number()));
  }

public:
  [[nodiscard]] uintmax_t position() const { return length - remaining; }
  [[nodiscard]] const std::string &field_name() const { return current_field; }

  [[nodiscard]] int64_t writer_precision() const
  {
    return static_cast<int64_t>(precision);
  }

  void read_header(const std::filesystem::path &path)
  {
    input.exceptions(std::ios::badbit | std::ios::failbit);
    input.open(path, std::ios::binary);
    length = remaining = std::filesystem::file_size(path);
    SDPB_ASSERT(read_head(Major::tag) == 55799,
                "Expected self-described CBOR");
    SDPB_ASSERT(read_size(Major::map) == 3,
                "Expected three fields in CBOR part");
    current_field = "version";
    SDPB_ASSERT(read_text() == "version" && read_head(Major::positive) == 1,
                "Missing or unknown CBOR part version");
    current_field = "precision";
    SDPB_ASSERT(read_text() == "precision", "Expected CBOR precision");
    precision = read_head(Major::positive);
    SDPB_ASSERT(precision && precision <= INT32_MAX, "Invalid CBOR precision");

    current_field = read_text();
  }

  std::optional<size_t> matrix_count()
  {
    if(current_field == "PositiveMatrixWithPrefactorArray")
      return read_size(Major::array);
    return std::nullopt;
  }

  void read(Json_PMP_Parser &parser)
  {
    const auto key = current_field;
    SDPB_ASSERT(parser.StartObject());
    SDPB_ASSERT(parser.Key(key.data(), key.size(), true));
    item(parser, key);
    SDPB_ASSERT(parser.EndObject(1));
    SDPB_ASSERT(remaining == 0
                  && input.peek() == std::char_traits<char>::eof(),
                "Trailing data after CBOR part");
  }
};

template <class F> auto read_part(const std::filesystem::path &path, F parse)
{
  Cbor_Reader reader;
  try
    {
      reader.read_header(path);
      return parse(reader);
    }
  catch(const std::exception &error)
    {
      SDPB_RUNTIME_ERROR("Error when parsing ", path, " at byte ",
                         reader.position(), " (field ", reader.field_name(),
                         "): ", error.what());
    }
}
}

std::optional<size_t> cbor_matrix_count(const std::filesystem::path &path)
{
  return read_part(path,
                   [](Cbor_Reader &reader) { return reader.matrix_count(); });
}

PMP_Read_Result
read_cbor(const std::filesystem::path &path,
          const std::function<bool(size_t)> &should_parse_matrix)
{
  return read_part(path, [&](Cbor_Reader &reader) {
    PMP_Read_Result result;
    Json_PMP_Parser parser(should_parse_matrix, [&](PMP_Read_Result &&value) {
      result = std::move(value);
    });
    reader.read(parser);
    result.writer_precision = reader.writer_precision();
    return result;
  });
}
}
