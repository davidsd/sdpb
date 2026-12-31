#include "write_pmp_info_json.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include "sdpb/sdpb_util/Byte_Buffer.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/gather_bytes.hxx"
#include "sdpb/sdpb_util/json/Json_Writer.hxx"

#include "sdpb/sdpb_util/BigFloat.hxx"

#include <utility>

namespace Sdpb
{
namespace
{
void write_damped_rational(Json_Writer &writer, const Damped_Rational &value)
{
  writer.StartObject();
  writer.Key("constant");
  writer.BigFloat(value.constant);
  writer.Key("base");
  writer.BigFloat(value.base);
  writer.Key("poles");
  writer.BigFloatArray(value.poles);
  writer.EndObject();
}

void write_pvm_info(std::ostream &output_stream, const PVM_Info &block)
{
  rapidjson::OStreamWrapper wrapper(output_stream);
  Json_Writer writer(wrapper);
  writer.StartObject();
  writer.Key("index");
  writer.Int(block.block_index);
  writer.Key("path");
  writer.String(block.block_path.string().c_str());
  if(!block.label.empty())
    {
      writer.Key("label");
      writer.String(block.label.c_str());
    }
  if(block.interval)
    {
      writer.Key("domain");
      writer.StartObject();
      writer.Key("interval");
      writer.StartArray();
      writer.String(block.interval->endpoints().lower.c_str());
      writer.String(block.interval->endpoints().upper.c_str());
      writer.EndArray();
      writer.Key("polynomialBasis");
      writer.String(block.interval->basis_name());
      writer.EndObject();
    }
  writer.Key("dim");
  writer.Uint64(block.dim);
  writer.Key("prefactor");
  write_damped_rational(writer, block.prefactor);
  writer.Key("reducedPrefactor");
  write_damped_rational(writer, block.reduced_prefactor);
  // The samples were truncated to the output precision. As in the old
  // gather, print those binary values at the conversion precision. Printing
  // from the shorter GMP numbers would abbreviate their decimal strings.
  const auto write_samples = [&](const std::vector<BigFloat> &values) {
    writer.StartArray();
    for(const auto &value : values)
      writer.BigFloat(BigFloat(value, gmp::Precision()));
    writer.EndArray();
  };
  writer.Key("samplePoints");
  write_samples(block.sample_points);
  writer.Key("sampleScalings");
  write_samples(block.sample_scalings);
  writer.Key("reducedSampleScalings");
  write_samples(block.reduced_sample_scalings);
  if(!block.encoding_scaling_factors.empty())
    {
      writer.Key("startMeasureFactors");
      write_samples(block.encoding_scaling_factors);
    }
  writer.EndObject();
  SDPB_ASSERT(writer.IsComplete());
}

void put(Byte_Writer &writer, const Damped_Rational &value)
{
  writer.put(value.constant);
  writer.put(value.base);
  writer.put(value.poles);
}
void get(Byte_Reader &reader, Damped_Rational &value)
{
  reader.get(value.constant);
  reader.get(value.base);
  reader.get(value.poles);
}

void put(Byte_Writer &writer, const PVM_Info &block)
{
  writer.put(block.block_index);
  writer.put(block.block_path.string());
  writer.put(block.label);
  writer.put(block.dim);
  writer.put(block.interval.has_value());
  if(block.interval)
    {
      writer.put(block.interval->endpoints().lower);
      writer.put(block.interval->endpoints().upper);
      writer.put(block.interval->polynomial_basis());
    }
  put(writer, block.prefactor);
  put(writer, block.reduced_prefactor);
  writer.put(block.sample_points);
  writer.put(block.sample_scalings);
  writer.put(block.reduced_sample_scalings);
  writer.put(block.encoding_scaling_factors);
}
void get(Byte_Reader &reader, PVM_Info &block)
{
  reader.get(block.block_index);
  block.block_path = reader.get<std::string>();
  block.label = reader.get<std::string>();
  reader.get(block.dim);
  if(reader.get<bool>())
    {
      Closed_Interval::Endpoints endpoints;
      reader.get(endpoints.lower);
      reader.get(endpoints.upper);
      block.interval.emplace(std::move(endpoints),
                             reader.get<Polynomial_Basis>());
    }
  get(reader, block.prefactor);
  get(reader, block.reduced_prefactor);
  reader.get(block.sample_points);
  reader.get(block.sample_scalings);
  reader.get(block.reduced_sample_scalings);
  reader.get(block.encoding_scaling_factors);
}

}

std::vector<PVM_Info> gather_pmp_info(const PMP_Info &pmp_info)
{
  Byte_Writer writer;
  for(const auto &block : pmp_info.blocks)
    put(writer, block);
  const auto bytes = gather_bytes(writer.bytes(), mpi::COMM_WORLD.comm);

  std::vector<PVM_Info> result(mpi::Rank() == 0 ? pmp_info.num_blocks : 0);
  for(Byte_Reader reader(bytes); !reader.at_end();)
    {
      PVM_Info block;
      get(reader, block);
      block.validate(pmp_info.num_blocks);
      auto &place = result.at(block.block_index);
      SDPB_ASSERT(place.block_index == -1, "block_", block.block_index,
                  " is on more than one rank");
      place = std::move(block);
    }
  return result;
}

void write_pmp_info_json(std::ostream &output_stream,
                         const std::vector<PVM_Info> &pmp_info,
                         const Reused_SDP *reuse)
{
  output_stream << '[';
  for(size_t index = 0; index < pmp_info.size(); ++index)
    {
      if(index != 0)
        output_stream << ',';
      const auto old_index
        = reuse == nullptr ? std::nullopt : reuse->new_to_old.at(index);
      if(old_index.has_value())
        {
          output_stream << reuse->renumbered_pmp_info_entry(old_index.value(),
                                                            index);
          continue;
        }
      const auto &block = pmp_info[index];
      block.validate(pmp_info.size());
      SDPB_ASSERT_EQUAL(static_cast<size_t>(block.block_index), index);
      write_pvm_info(output_stream, block);
    }
  output_stream << ']';
}
}
