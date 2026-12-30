#pragma once

#include "sdpb/pmp/Closed_Interval.hxx"
#include "sdpb/sdpb_util/json/Abstract_Json_Object_Parser.hxx"
#include "sdpb/sdpb_util/json/Json_String_Parser.hxx"
#include "sdpb/sdpb_util/json/Json_Vector_Parser.hxx"

namespace Sdpb
{
class Json_Positivity_Domain_Parser final
    : public Abstract_Json_Object_Parser<std::optional<Closed_Interval>>
{
  std::optional<std::vector<std::string>> endpoints;
  std::optional<std::string> basis;
  Json_Vector_Parser<Json_String_Parser> interval_parser;
  Json_String_Parser basis_parser;

public:
  Json_Positivity_Domain_Parser(
    const bool skip, const std::function<void(value_type &&)> &on_parsed)
      : Abstract_Json_Object_Parser(skip, on_parsed),
        interval_parser(skip,
                        [this](auto &&value) {
                          SDPB_ASSERT(!endpoints, "Duplicate domain.interval");
                          endpoints = std::move(value);
                        }),
        basis_parser(skip, [this](auto &&value) {
          SDPB_ASSERT(!basis, "Duplicate domain.polynomialBasis");
          basis = std::move(value);
        })
  {}

  Abstract_Json_Reader_Handler &element_parser(const std::string &key) override
  {
    if(key == "interval")
      return interval_parser;
    if(key == "polynomialBasis")
      return basis_parser;
    SDPB_RUNTIME_ERROR("Unknown domain key ", key);
  }

  value_type get_result() override
  {
    SDPB_ASSERT(!basis || *basis == "monomial" || *basis == "chebyshev",
                "Expected monomial or chebyshev in domain.polynomialBasis");
    const auto convention = basis == "chebyshev" ? Polynomial_Basis::chebyshev
                                                 : Polynomial_Basis::monomial;
    if(!endpoints)
      {
        SDPB_ASSERT(convention == Polynomial_Basis::monomial,
                    "Chebyshev coefficients require domain.interval");
        return std::nullopt;
      }
    SDPB_ASSERT_EQUAL(endpoints->size(), 2, "Expected domain.interval [a,b]");
    return Closed_Interval({endpoints->at(0), endpoints->at(1)}, convention);
  }

  void clear_result() override
  {
    endpoints.reset();
    basis.reset();
  }

  void reset_element_parsers(const bool skip) override
  {
    interval_parser.reset(skip);
    basis_parser.reset(skip);
  }
};
}
