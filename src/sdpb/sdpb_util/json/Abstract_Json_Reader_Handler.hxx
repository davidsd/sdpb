#pragma once

#include "sdpb/sdpb_util/assert.hxx"

#include <rapidjson/rapidjson.h>
#include <rapidjson/encodings.h>

#include <cstdint>
#include <gmp.h>
#include <rapidjson/reader.h>

namespace Sdpb
{
// This abstract class duplicates rapidjson::BaseReaderHandler interface.
// We cannot store, e.g., vector of pointers to rapidjson::BaseReaderHandler<Encoding, Derived>
// because we have to specify the template parameter Derived (which is different for different classes)
// But we can store pointers to Abstract_Json_Reader_Handler instead.
struct Abstract_Json_Reader_Handler
    : rapidjson::BaseReaderHandler<rapidjson::UTF8<>,
                                   Abstract_Json_Reader_Handler>
{
  using SizeType = rapidjson::SizeType;
  using Ch = rapidjson::UTF8<>::Ch;

  // BaseReaderHandler interface
  // NB: do not ovverride these functions,
  // override virtual json_XXX() instead, see below!

  bool Default() { return json_default(); }
  bool Null() { return json_null(); }
  bool Bool(bool b) { return json_bool(b); }
  bool Int(int i) { return json_int(i); }
  bool Uint(unsigned i) { return json_uint(i); }
  bool Int64(int64_t i) { return json_int64(i); }
  bool Uint64(uint64_t i) { return json_uint64(i); }
  bool Double(double d) { return json_double(d); }
  bool RawNumber(const Ch *str, SizeType length, bool copy)
  {
    return json_raw_number(str, length, copy);
  }
  bool String(const Ch *str, SizeType length, bool copy)
  {
    return json_string(str, length, copy);
  }
  bool StartObject() { return json_start_object(); }
  bool Key(const Ch *str, SizeType length, bool copy)
  {
    return json_key(str, length, copy);
  }
  bool EndObject(SizeType memberCount) { return json_end_object(memberCount); }
  bool StartArray() { return json_start_array(); }
  bool EndArray(SizeType elementCount) { return json_end_array(elementCount); }

  // Implementing BaseReaderHandler interface via virtual functions

#define SDPB_VIRTUAL_NOT_IMPLEMENTED(func)                                    \
  [[noreturn]] virtual func                                                   \
  {                                                                           \
    SDPB_RUNTIME_ERROR("Not implemented: function '", #func, "' in class: '", \
                  typeid(*this).name(), "'");                                 \
  }

  SDPB_VIRTUAL_NOT_IMPLEMENTED(bool json_default())
  SDPB_VIRTUAL_NOT_IMPLEMENTED(bool json_null())
  SDPB_VIRTUAL_NOT_IMPLEMENTED(bool json_bool(bool /*b*/))
  SDPB_VIRTUAL_NOT_IMPLEMENTED(bool json_int(int /*i*/))
  SDPB_VIRTUAL_NOT_IMPLEMENTED(bool json_uint(unsigned /*i*/))
  SDPB_VIRTUAL_NOT_IMPLEMENTED(bool json_int64(int64_t /*i*/))
  SDPB_VIRTUAL_NOT_IMPLEMENTED(bool json_uint64(uint64_t /*i*/))
  // CBOR can supply a finite binary value in place of a decimal string.
  // The value belongs to the reader and is valid only during the call.
  SDPB_VIRTUAL_NOT_IMPLEMENTED(bool binary_number(mpf_srcptr))
  SDPB_VIRTUAL_NOT_IMPLEMENTED(bool json_double(double /*d*/))
  SDPB_VIRTUAL_NOT_IMPLEMENTED(bool json_raw_number(const Ch * /*str*/,
                                               SizeType /*length*/,
                                               bool /*copy*/))
  SDPB_VIRTUAL_NOT_IMPLEMENTED(bool json_string(const Ch * /*str*/,
                                           SizeType /*length*/, bool /*copy*/))
  SDPB_VIRTUAL_NOT_IMPLEMENTED(bool json_start_object())
  SDPB_VIRTUAL_NOT_IMPLEMENTED(bool json_key(const Ch * /*str*/,
                                        SizeType /*length*/, bool /*copy*/))
  SDPB_VIRTUAL_NOT_IMPLEMENTED(bool json_end_object(SizeType /*memberCount*/))
  SDPB_VIRTUAL_NOT_IMPLEMENTED(bool json_start_array())
  SDPB_VIRTUAL_NOT_IMPLEMENTED(bool json_end_array(SizeType /*elementCount*/))

protected:
  ~Abstract_Json_Reader_Handler() = default;
};
}
