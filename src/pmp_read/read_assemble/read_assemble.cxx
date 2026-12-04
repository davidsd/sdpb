// pmp2sdp's assembled-part input: a part binding and its part plan, format version 3.
//
// An input file "<name>.bind3.json" (a part binding v3) stands for one continuum part of a PMP at one point. It names
//   plan, plan_sha256   the part plan (".plan3.json", the same file at every point where the part doesn't change), checked by
//                       its SHA-256: its functions (node set, root, shift, files at the nodes), its chunks' entries as terms
//                       [function, coefficient], its prefactor and reduced prefactor, and its cost;
//   numeric             the part as hyperion writes it at this point (the "template"): the entries the plan doesn't assemble
//                       (those with a function no store serves) are taken from it;
//   roots               where each store named by the plan's functions is;
//   weights             the point's exact weights in each of the plan's node sets (a set of one node has ["1/1"]);
//   precision p         hyperion's precision: leading coefficients <= sqrt(2^(1-p)) are dropped, as
//                       Bootstrap.Math.Polynomial.chopCoefficients does when the part is written;
//   zero_chunks         the chunks hyperion wrote as zero chunks (checked against the plan's numeric entries);
//   operators           (optional) named linear maps on the derivative index, the point's
//                       numbers like the weights: {"<name>": {"rows": [{"d": [m, n], "terms": [[[m', n'], "coef"], ...]}]}}.
//                       A function of the plan with "operator": "<name>" is M . (sum_j w_j N_j) in place of sum_j w_j N_j:
//                       derivative (m, n) of it is sum over the row's terms of coef * [sum_j w_j N_{j,(m',n')}]. This is
//                       how a layer that a store's files don't contain is applied exactly at the point (the blocks_3d
//                       prefactor for a table stored at a reference Delta_1 + Delta_2). The reader knows no more about
//                       it than about the interpolation rule behind the weights. A function without "operator" is
//                       summed exactly as before.
// An entry is assembled exactly when every function in it is served (has files). Each such entry (r, c) and slot k (a
// derivative (m, n) of a chunk's crossing equation) becomes
//   P(x) = sum_terms a * b^s / (m! n!) * [sum_j w_j N_{key,j,(m,n)}](x + s) * prod_{q in Q \ (poles_key - s)} (x - q),
// where N_{key,j} and poles_key are the function's numerator and poles in its store file at node j (they must have the same
// poles at every node), s its shift, b = 12 - 8 sqrt 2, and Q the plan's prefactor poles. The functions are summed in the
// order of their first use among the assembled entries. Then the matrix is built exactly as the JSON reader builds it (same
// prefactors, same maxNumPoles), so pmp2sdp's sampling, bases and output are unchanged. The same formula was checked by
// value against hyperion's parts (<= 5.2e-241).
//
// The store files are decoded here: Haskell `store` of DampedRational (Map (Int,Int) (Polynomial (Rounded 'TowardZero p)))
// (MultiSet Rational), after a 4-byte prefix; Rounded as (Integer mantissa, Int exponent); Integer as a tag byte (0: Int64;
// 1/2: positive/negative, Int64 byte count, little-endian bytes); Map, Vector and MultiSet as an Int64 count then elements.

#include "pmp_read/PMP_File_Parse_Result.hxx"
#include "pmp_read/read_json/Json_Polynomial_Parser.hxx"
#include "sdpb_util/json/Abstract_Json_Object_Parser.hxx"
#include "sdpb_util/json/Json_Damped_Rational_Parser.hxx"
#include "sdpb_util/json/Json_Vector_Parser.hxx"
#include "sdpb_util/json/parse_json.hxx"
#include "sdpb_util/assert.hxx"
#include "sdpb_util/Boost_Float.hxx"

#include <rapidjson/document.h>
#include <rapidjson/error/en.h>

#include <gmpxx.h>

#include <chrono>
#include <cmath>
#include <initializer_list>
#include <limits>
#include <set>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

namespace fs = std::filesystem;

namespace
{
  // The template part as written: its polynomials and prefactors, without building its Polynomial_Vector_Matrix (a partial
  // template, zero where the plan assembles, may have too low a degree for one). Only these three keys are expected: anything
  // else (samplePoints, bilinearBasis, ...) is an error, since the assembled matrix is built from these alone.
  using Raw_Polynomials = std::vector<std::vector<Polynomial_Vector>>;
  struct Raw_Matrix
  {
    std::optional<Raw_Polynomials> polynomials;
    std::optional<Damped_Rational> prefactor, reduced_prefactor;
  };
  class Json_Raw_Matrix_Parser final
      : public Abstract_Json_Object_Parser<Raw_Matrix>
  {
    Raw_Matrix result;
    Json_Vector_Parser<Json_Vector_Parser<Json_Vector_Parser<Json_Polynomial_Parser>>>
      polynomials_parser;
    Json_Damped_Rational_Parser prefactor_parser, reduced_prefactor_parser;

  public:
    Json_Raw_Matrix_Parser(const bool skip,
                           const std::function<void(Raw_Matrix &&)> &on_parsed,
                           const std::function<void()> &on_skipped)
        : Abstract_Json_Object_Parser(skip, on_parsed, on_skipped),
          polynomials_parser(skip,
                             [this](auto &&v) { result.polynomials = std::move(v); }),
          prefactor_parser(skip,
                           [this](auto &&v) { result.prefactor = std::move(v); }),
          reduced_prefactor_parser(skip, [this](auto &&v) {
            result.reduced_prefactor = std::move(v);
          })
    {}

  protected:
    Abstract_Json_Reader_Handler &element_parser(const std::string &key) override
    {
      if(key == "polynomials")
        return polynomials_parser;
      if(key == "prefactor" || key == "DampedRational")
        return prefactor_parser;
      if(key == "reducedPrefactor")
        return reduced_prefactor_parser;
      RUNTIME_ERROR("assembled part's template: unexpected key=", key);
    }

  public:
    value_type get_result() override { return std::move(result); }
    void clear_result() override { result = Raw_Matrix(); }
    void reset_element_parsers(const bool skip) override
    {
      polynomials_parser.reset(skip);
      prefactor_parser.reset(skip);
      reduced_prefactor_parser.reset(skip);
    }
  };
  class Json_Raw_Template_Parser final
      : public Abstract_Json_Object_Parser<std::vector<Raw_Matrix>>
  {
    std::vector<Raw_Matrix> result;
    Json_Vector_Parser<Json_Raw_Matrix_Parser> matrices_parser;

  public:
    explicit Json_Raw_Template_Parser(
      const std::function<void(std::vector<Raw_Matrix> &&)> &on_parsed)
        : Abstract_Json_Object_Parser(false, on_parsed, [] {}),
          matrices_parser(false,
                          [this](auto &&v) { result = std::move(v); })
    {}

  protected:
    Abstract_Json_Reader_Handler &element_parser(const std::string &key) override
    {
      if(key == "PositiveMatrixWithPrefactorArray")
        return matrices_parser;
      RUNTIME_ERROR("assembled part's template: unexpected key=", key);
    }

  public:
    value_type get_result() override { return std::move(result); }
    void clear_result() override { result.clear(); }
    void reset_element_parsers(const bool skip) override
    {
      matrices_parser.reset(skip);
    }
  };

  using Clock = std::chrono::steady_clock;
  double seconds_since(const Clock::time_point &t)
  {
    return std::chrono::duration<double>(Clock::now() - t).count();
  }

  // ---- plan v3 ----

  // SHA-256 (FIPS 180-4), to check that a binding's part plan is the one it was written for.
  std::string sha256_hex(const std::string &data)
  {
    static const uint32_t k[64] = {
      0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
      0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
      0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
      0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
      0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
      0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
      0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
      0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2};
    uint32_t h[8] = {0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a,
                     0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19};
    auto rotr = [](uint32_t x, int n) { return (x >> n) | (x << (32 - n)); };
    std::string m = data;
    const uint64_t bits = uint64_t(data.size()) * 8;
    m.push_back(char(0x80));
    while(m.size() % 64 != 56)
      m.push_back(0);
    for(int i = 7; i >= 0; --i)
      m.push_back(char((bits >> (8 * i)) & 0xff));
    for(size_t off = 0; off < m.size(); off += 64)
      {
        uint32_t w[64];
        for(int i = 0; i < 16; ++i)
          w[i] = (uint32_t(uint8_t(m[off + 4 * i])) << 24) | (uint32_t(uint8_t(m[off + 4 * i + 1])) << 16)
                 | (uint32_t(uint8_t(m[off + 4 * i + 2])) << 8) | uint32_t(uint8_t(m[off + 4 * i + 3]));
        for(int i = 16; i < 64; ++i)
          {
            const uint32_t s0 = rotr(w[i - 15], 7) ^ rotr(w[i - 15], 18) ^ (w[i - 15] >> 3);
            const uint32_t s1 = rotr(w[i - 2], 17) ^ rotr(w[i - 2], 19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16] + s0 + w[i - 7] + s1;
          }
        uint32_t a = h[0], b = h[1], c = h[2], d = h[3], e = h[4], f = h[5], g = h[6], hh = h[7];
        for(int i = 0; i < 64; ++i)
          {
            const uint32_t S1 = rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25);
            const uint32_t ch = (e & f) ^ (~e & g);
            const uint32_t t1 = hh + S1 + ch + k[i] + w[i];
            const uint32_t S0 = rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22);
            const uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
            const uint32_t t2 = S0 + maj;
            hh = g; g = f; f = e; e = d + t1; d = c; c = b; b = a; a = t1 + t2;
          }
        h[0] += a; h[1] += b; h[2] += c; h[3] += d; h[4] += e; h[5] += f; h[6] += g; h[7] += hh;
      }
    std::ostringstream os;
    for(auto x : h)
      for(int i = 3; i >= 0; --i)
        os << "0123456789abcdef"[(x >> (8 * i + 4)) & 0xf] << "0123456789abcdef"[(x >> (8 * i)) & 0xf];
    return os.str();
  }

  std::string read_text(const fs::path &p)
  {
    std::ifstream in(p, std::ios::binary);
    ASSERT(in.good(), "cannot read ", p);
    std::ostringstream ss;
    ss << in.rdbuf();
    return ss.str();
  }

  rapidjson::Document parse_doc(const fs::path &p, const std::string &text)
  {
    rapidjson::Document d;
    d.Parse(text.data(), text.size());
    ASSERT(!d.HasParseError(), p, ": not JSON: ", rapidjson::GetParseError_En(d.GetParseError()), " at offset ",
           d.GetErrorOffset());
    ASSERT(d.IsObject(), p, ": not a JSON object");
    return d;
  }

  const rapidjson::Value &member(const rapidjson::Value &v, const char *name, const fs::path &p)
  {
    const auto it = v.FindMember(name);
    ASSERT(it != v.MemberEnd(), p, ": no \"", name, "\"");
    return it->value;
  }
  std::string str_member(const rapidjson::Value &v, const char *name, const fs::path &p)
  {
    const auto &x = member(v, name, p);
    ASSERT(x.IsString(), p, ": \"", name, "\" is not a string");
    return std::string(x.GetString(), x.GetStringLength());
  }
  // a member this reader doesn't know is refused, not skipped: a reader that skipped
  // "operators" would write the functions without their operator, silently wrong (2^-12.5 off for an O(2) block).
  void known_members(const rapidjson::Value &v, std::initializer_list<const char *> known, const fs::path &p,
                     const char *what)
  {
    for(auto &m : v.GetObject())
      {
        bool ok = false;
        for(const char *k : known)
          ok = ok || std::string(k) == m.name.GetString();
        ASSERT(ok, p, ": ", what, " has a member \"", m.name.GetString(),
               "\" that this pmp2sdp does not read (a newer writer, or a feature not merged here)");
      }
  }
  int64_t int_member(const rapidjson::Value &v, const char *name, const fs::path &p)
  {
    const auto &x = member(v, name, p);
    ASSERT(x.IsInt64(), p, ": \"", name, "\" is not an integer");
    return x.GetInt64();
  }
  void check_format(const rapidjson::Value &d, const char *format, const fs::path &p)
  {
    ASSERT(str_member(d, "format", p) == format && int_member(d, "version", p) == 3, p, ": not a ", format,
           " version 3");
  }
  mpq_class rational(const std::string &s, const fs::path &p)
  {
    mpq_class q;
    ASSERT(q.set_str(s, 10) == 0, p, ": not a rational: ", s);
    q.canonicalize();
    return q;
  }

  // The part binding (.bind3.json): one part at one point.
  struct Spec
  {
    fs::path template_path, plan_path; // "numeric", "plan"
    std::string plan_sha256;
    std::map<std::string, fs::path> roots;
    std::map<std::string, std::vector<mpq_class>> weights;
    // "operators": name -> output derivative -> terms (input derivative, coefficient as written)
    using Operator = std::map<std::pair<long, long>, std::vector<std::pair<std::pair<long, long>, std::string>>>;
    std::map<std::string, Operator> operators;
    long chop_bits = 0;                // "precision"
    // The chunks hyperion wrote as zero chunks, when it gives them
    bool has_zero_chunks = false;
    std::set<long> zero_chunks;
  };

  Spec read_spec(const fs::path &path)
  {
    const std::string text = read_text(path);
    const rapidjson::Document d = parse_doc(path, text);
    check_format(d, "pmp-part-binding", path);
    known_members(d, {"format", "version", "comment", "plan", "plan_sha256", "numeric", "roots", "weights", "precision",
                      "zero_chunks", "operators"}, path, "the binding");
    Spec spec;
    spec.plan_path = str_member(d, "plan", path);
    spec.plan_sha256 = str_member(d, "plan_sha256", path);
    spec.template_path = str_member(d, "numeric", path);
    spec.chop_bits = int_member(d, "precision", path);
    ASSERT(spec.chop_bits > 0, path, ": precision ", spec.chop_bits);
    const auto &roots = member(d, "roots", path);
    ASSERT(roots.IsObject(), path, ": \"roots\" is not an object");
    for(auto &r : roots.GetObject())
      {
        ASSERT(r.value.IsString(), path, ": root ", r.name.GetString(), " is not a path");
        spec.roots[r.name.GetString()] = r.value.GetString();
      }
    const auto &weights = member(d, "weights", path);
    ASSERT(weights.IsObject(), path, ": \"weights\" is not an object");
    for(auto &g : weights.GetObject())
      {
        ASSERT(g.value.IsArray() && !g.value.Empty(), path, ": the weights of ", g.name.GetString(),
               " are not a list of rationals");
        auto &w = spec.weights[g.name.GetString()];
        for(auto &x : g.value.GetArray())
          {
            ASSERT(x.IsString(), path, ": a weight of ", g.name.GetString(), " is not a string");
            w.push_back(rational(x.GetString(), path));
          }
      }
    const auto ops = d.FindMember("operators");
    if(ops != d.MemberEnd())
      {
        ASSERT(ops->value.IsObject(), path, ": \"operators\" is not an object");
        const auto pair_of = [&path](const rapidjson::Value &v) {
          ASSERT(v.IsArray() && v.Size() == 2 && v[0].IsInt64() && v[1].IsInt64(), path,
                 ": an operator's derivative is not a pair (m, n)");
          return std::pair<long, long>(v[0].GetInt64(), v[1].GetInt64());
        };
        for(auto &o : ops->value.GetObject())
          {
            auto &op = spec.operators[o.name.GetString()];
            const auto &rows = member(o.value, "rows", path);
            ASSERT(rows.IsArray(), path, ": operator ", o.name.GetString(), ": \"rows\" is not a list");
            for(auto &row : rows.GetArray())
              {
                const auto dout = pair_of(member(row, "d", path));
                ASSERT(op.count(dout) == 0, path, ": operator ", o.name.GetString(), " has two rows for derivative (",
                       dout.first, ",", dout.second, ")");
                auto &terms = op[dout];
                const auto &ts = member(row, "terms", path);
                ASSERT(ts.IsArray(), path, ": operator ", o.name.GetString(), ": \"terms\" is not a list");
                for(auto &t : ts.GetArray())
                  {
                    ASSERT(t.IsArray() && t.Size() == 2 && t[1].IsString(), path, ": operator ", o.name.GetString(),
                           ": a term is not [[m, n], coefficient]");
                    terms.emplace_back(pair_of(t[0]), std::string(t[1].GetString(), t[1].GetStringLength()));
                  }
              }
          }
      }
    const auto zc = d.FindMember("zero_chunks");
    if(zc != d.MemberEnd())
      {
        ASSERT(zc->value.IsArray(), path, ": \"zero_chunks\" is not a list");
        spec.has_zero_chunks = true;
        for(auto &x : zc->value.GetArray())
          {
            ASSERT(x.IsInt64(), path, ": a zero chunk is not an integer");
            spec.zero_chunks.insert(x.GetInt64());
          }
      }
    return spec;
  }

  struct Key
  {
    std::string group, root;
    std::string op; // The binding's operator applied after the node sum; empty: none
    mpq_class shift;
    std::vector<std::string> files; // relative to the root
  };
  struct Chunk
  {
    size_t slot0;
    std::vector<std::pair<long, long>> derivs;
  };
  struct Entry
  {
    long chunk, r, c;
    std::vector<std::pair<size_t, std::string>> terms; // (key, coefficient)
  };
  struct Kept
  {
    long chunk;
    size_t slot0, nderivs;
    long r, c;
  };
  struct Plan
  {
    std::string name;
    size_t slots = 0;
    // the part's prefactors (the plan's own fields); the numeric entries (r <= c, a function in them that no store serves),
    // with their chunk's slots; the plan's cost, for pmp2sdp's distribution of files over ranks
    std::optional<Damped_Rational> prefactor, reduced_prefactor;
    std::vector<Kept> kept;
    size_t cost = 0;
    // the served functions, in the order of their first use among the assembled entries (the order the keys are summed in)
    std::vector<Key> keys;
    std::map<long, Chunk> chunks;
    std::vector<Entry> entries;
  };

  // The part plan (.plan3.json). An entry is assembled exactly when every function in it has files (is served by a store);
  // otherwise it is numeric, taken from the part hyperion computed.
  Plan read_plan(const fs::path &path, const std::string &sha256, const bool full)
  {
    const std::string text = read_text(path);
    const std::string have = sha256_hex(text);
    ASSERT(have == sha256, path, ": its SHA-256 is ", have, ", not the binding's ", sha256,
           ": the plan is not the one the binding was written for");
    const rapidjson::Document d = parse_doc(path, text);
    check_format(d, "pmp-part-plan", path);
    Plan plan;
    const auto &part = member(d, "part", path);
    plan.name = str_member(part, "name", path);
    ASSERT(str_member(part, "kind", path) == "continuum", path, ": pmp2sdp assembles continuum parts only");
    plan.slots = int_member(d, "slots", path);
    plan.cost = int_member(d, "cost", path);
    if(!full)
      return plan;

    for(const char *name : {"prefactor", "reducedPrefactor"})
      {
        std::optional<Damped_Rational> dr;
        Json_Damped_Rational_Parser parser(false, [&dr](Damped_Rational &&v) { dr = std::move(v); });
        member(d, name, path).Accept(parser);
        ASSERT(dr.has_value(), path, ": \"", name, "\" is not a damped rational");
        (std::string(name) == "prefactor" ? plan.prefactor : plan.reduced_prefactor) = std::move(dr);
      }

    std::map<std::string, size_t> groups;
    for(auto &g : member(d, "groups", path).GetObject())
      {
        ASSERT(g.value.IsInt64() && g.value.GetInt64() > 0, path, ": node set ", g.name.GetString());
        groups[g.name.GetString()] = g.value.GetInt64();
      }
    std::vector<std::vector<std::pair<long, long>>> dsets;
    for(auto &ds : member(d, "derivative_sets", path).GetArray())
      {
        dsets.emplace_back();
        for(auto &mn : ds.GetArray())
          {
            ASSERT(mn.IsArray() && mn.Size() == 2 && mn[0].IsInt64() && mn[1].IsInt64(), path,
                   ": a derivative is not a pair (m, n)");
            dsets.back().emplace_back(mn[0].GetInt64(), mn[1].GetInt64());
          }
      }
    // the functions: served (with files) or not
    struct Function
    {
      bool served = false;
      Key key;
    };
    std::vector<Function> fns;
    for(auto &f : member(d, "functions", path).GetArray())
      {
        Function fn;
        known_members(f, {"id", "kind", "label", "coordinate", "spin", "internal", "params", "shift", "group", "root",
                          "files", "operator"}, path, "a function of the plan");
        const auto files = f.FindMember("files");
        if(files != f.MemberEnd())
          {
            fn.served = true;
            fn.key.group = str_member(f, "group", path);
            fn.key.root = str_member(f, "root", path);
            fn.key.shift = rational(str_member(f, "shift", path), path);
            const auto fop = f.FindMember("operator");
            if(fop != f.MemberEnd())
              {
                ASSERT(fop->value.IsString() && fop->value.GetStringLength() > 0, path, ": function ", fns.size(),
                       ": \"operator\" is not a name");
                fn.key.op = fop->value.GetString();
              }
            for(auto &x : files->value.GetArray())
              {
                ASSERT(x.IsString(), path, ": a file of function ", fns.size(), " is not a path");
                fn.key.files.emplace_back(x.GetString(), x.GetStringLength());
              }
            const auto g = groups.find(fn.key.group);
            ASSERT(g != groups.end() && g->second == fn.key.files.size(), path, ": function ", fns.size(), " has ",
                   fn.key.files.size(), " files in node set ", fn.key.group, ", which the plan's groups don't give");
          }
        fns.push_back(std::move(fn));
      }
    std::vector<long> key_of(fns.size(), -1);
    for(auto &ch : member(d, "chunks", path).GetArray())
      {
        const auto z = ch.FindMember("zero");
        if(z != ch.MemberEnd() && z->value.IsBool() && z->value.GetBool())
          continue;
        const long ci = int_member(ch, "index", path);
        const size_t slot0 = int_member(ch, "slot0", path);
        const auto &ds = dsets.at(int_member(ch, "derivatives", path));
        bool used = false;
        for(auto &e : member(ch, "entries", path).GetArray())
          {
            const long r = int_member(e, "r", path), c = int_member(e, "c", path);
            const auto &terms = member(e, "terms", path).GetArray();
            bool served = true;
            for(auto &t : terms)
              {
                ASSERT(t.IsArray() && t.Size() == 2 && t[0].IsInt64() && t[1].IsString(), path, ": chunk ", ci,
                       ": a term is not [function, coefficient]");
                served = served && fns.at(t[0].GetInt64()).served;
              }
            if(!served)
              {
                plan.kept.push_back({ci, slot0, ds.size(), r, c});
                continue;
              }
            Entry entry{ci, r, c, {}};
            for(auto &t : terms)
              {
                const size_t fi = t[0].GetInt64();
                if(key_of[fi] < 0)
                  {
                    key_of[fi] = plan.keys.size();
                    plan.keys.push_back(fns[fi].key);
                  }
                entry.terms.emplace_back(key_of[fi], std::string(t[1].GetString(), t[1].GetStringLength()));
              }
            plan.entries.push_back(std::move(entry));
            used = true;
          }
        if(used)
          plan.chunks[ci] = Chunk{slot0, ds};
      }
    return plan;
  }

  // A store file's bytes, read in order.
  struct Store_Reader
  {
    std::vector<char> bytes;
    size_t pos = 0;
    fs::path path;
    Store_Reader(const fs::path &p, std::vector<char> &&b)
        : bytes(std::move(b)), path(p)
    {}
    void need(size_t n) const
    {
      ASSERT(pos + n <= bytes.size(), path, ": truncated at byte ", pos);
    }
    int64_t i64()
    {
      need(8);
      int64_t v;
      std::memcpy(&v, bytes.data() + pos, 8);
      pos += 8;
      return v;
    }
    uint8_t u8()
    {
      need(1);
      return static_cast<uint8_t>(bytes[pos++]);
    }
    void integer(mpz_class &z)
    {
      const auto tag = u8();
      if(tag == 0)
        {
          const int64_t v = i64();
          mpz_set_si(z.get_mpz_t(), v);
          return;
        }
      ASSERT(tag == 1 || tag == 2, path, ": Integer tag ", int(tag),
             " at byte ", pos - 1);
      const int64_t n = i64();
      need(n);
      mpz_import(z.get_mpz_t(), n, -1, 1, 0, 0, bytes.data() + pos);
      pos += n;
      if(tag == 2)
        mpz_neg(z.get_mpz_t(), z.get_mpz_t());
    }
    void skip_integer()
    {
      const auto tag = u8();
      if(tag == 0)
        {
          need(8);
          pos += 8;
          return;
        }
      ASSERT(tag == 1 || tag == 2, path, ": Integer tag ", int(tag));
      const int64_t n = i64();
      need(n);
      pos += n;
    }
  };

  using Poly = std::vector<mpf_class>;

  struct Composite
  {
    std::map<std::pair<long, long>, Poly> numerator; // only the derivatives asked for
    std::vector<std::pair<mpq_class, int64_t>> poles; // ascending occurrence list
  };

  // A store file's bytes
  std::vector<char> read_file(const fs::path &p)
  {
    std::ifstream in(p, std::ios::binary);
    ASSERT(in.good(), "cannot read ", p);
    in.seekg(0, std::ios::end);
    std::vector<char> bytes(in.tellg());
    in.seekg(0);
    in.read(bytes.data(), bytes.size());
    ASSERT(in.good(), "cannot read ", p);
    return bytes;
  }

  Composite
  read_composite(const fs::path &path, std::vector<char> &&bytes,
                 const std::set<std::pair<long, long>> &wanted,
                 const mp_bitcnt_t prec, std::string &magic)
  {
    Store_Reader r(path, std::move(bytes));
    r.need(4);
    const std::string m(r.bytes.data(), 4);
    if(magic.empty())
      magic = m;
    ASSERT(m == magic, path, ": its 4-byte prefix differs from the others'");
    r.pos = 4;
    Composite comp;
    const int64_t nderivs = r.i64();
    mpz_class z;
    for(int64_t i = 0; i < nderivs; ++i)
      {
        const long m_ = r.i64(), n_ = r.i64();
        const int64_t len = r.i64();
        const bool keep = wanted.count({m_, n_}) > 0;
        Poly poly;
        if(keep)
          poly.reserve(len);
        for(int64_t k = 0; k < len; ++k)
          {
            if(!keep)
              {
                r.skip_integer();
                r.i64();
                continue;
              }
            r.integer(z);
            const int64_t e = r.i64();
            mpf_class f(0, prec);
            mpf_set_z(f.get_mpf_t(), z.get_mpz_t());
            if(e >= 0)
              mpf_mul_2exp(f.get_mpf_t(), f.get_mpf_t(), e);
            else
              mpf_div_2exp(f.get_mpf_t(), f.get_mpf_t(), -e);
            poly.push_back(std::move(f));
          }
        if(keep)
          comp.numerator[{m_, n_}] = std::move(poly);
      }
    const int64_t npoles = r.i64();
    mpz_class num, den;
    for(int64_t i = 0; i < npoles; ++i)
      {
        r.integer(num);
        r.integer(den);
        const int64_t occ = r.i64();
        mpq_class q(num, den);
        q.canonicalize();
        comp.poles.emplace_back(q, occ);
      }
    ASSERT_EQUAL(r.pos, r.bytes.size(), path, ": trailing bytes");
    for(auto &d : wanted)
      ASSERT(comp.numerator.count(d) > 0, path, ": no derivative (", d.first,
             ",", d.second, ")");
    return comp;
  }

  mpf_class to_mpf(const mpq_class &q, const mp_bitcnt_t prec)
  {
    mpf_class f(0, prec);
    mpf_set_q(f.get_mpf_t(), q.get_mpq_t());
    return f;
  }

  // p(x) -> p(x + s), in place (repeated synthetic division)
  void taylor_shift(Poly &p, const mpf_class &s, mpf_class &tmp)
  {
    const size_t n = p.size();
    for(size_t k = 0; k + 1 < n; ++k)
      for(size_t j = n - 1; j-- > k;)
        {
          mpf_mul(tmp.get_mpf_t(), s.get_mpf_t(), p[j + 1].get_mpf_t());
          mpf_add(p[j].get_mpf_t(), p[j].get_mpf_t(), tmp.get_mpf_t());
        }
  }

  // p * prod (x - q)
  Poly times_roots(const Poly &p, const std::vector<mpf_class> &roots,
                   const mp_bitcnt_t prec)
  {
    Poly out(p);
    mpf_class tmp(0, prec);
    for(auto &q : roots)
      {
        out.emplace_back(0, prec);
        for(size_t j = out.size() - 1; j > 0; --j)
          {
            // new[j] = old[j-1] - q old[j]
            mpf_mul(tmp.get_mpf_t(), q.get_mpf_t(), out[j].get_mpf_t());
            mpf_sub(out[j].get_mpf_t(), out[j - 1].get_mpf_t(),
                    tmp.get_mpf_t());
          }
        mpf_mul(out[0].get_mpf_t(), out[0].get_mpf_t(), q.get_mpf_t());
        mpf_neg(out[0].get_mpf_t(), out[0].get_mpf_t());
      }
    return out;
  }

  double log2_abs(const mpf_class &x)
  {
    if(sgn(x) == 0)
      return -std::numeric_limits<double>::infinity();
    long e;
    const double d = mpf_get_d_2exp(&e, x.get_mpf_t());
    return std::log2(std::abs(d)) + e;
  }
}

// The cost pmp2sdp's file distribution gives an assembled part: its plan's "cost" (the full part's size). Without it, every
// rank would count each binding as its few bytes, and a few ranks would get all the parts (1,279 s for
// one SDP on one node); the template, which hyperion writes with zero chunks where the plan assembles, is no measure either.
size_t assemble_input_cost(const fs::path &path)
{
  const Spec spec = read_spec(path);
  return read_plan(spec.plan_path, spec.plan_sha256, false).cost;
}

// a part binding v3 stands for its part in pmp2sdp's input list
bool is_part_binding(const fs::path &path)
{
  const std::string n = path.filename().string(), suffix = ".bind3.json";
  return n.size() > suffix.size() && n.compare(n.size() - suffix.size(), suffix.size(), suffix) == 0;
}

// An assembled part is built by every rank of its group (read_polynomial_matrix_program's mapping gives a file
// floor(cost * ranks / total cost) ranks, as for any input; a part has one matrix, so before this only one of them worked and
// the largest part set the call's reading time). The work is split by derivative (m, n): rank s of the group (counted from
// the matrix's owner, s = 0) builds every slot whose derivative is in its share, for every key, in the same key order. Each
// accumulator acc[entry][k][group] is then summed on one rank in the same order as on a single rank, so the polynomials are
// the same bits whatever the group's size; the owner gathers them (El::BigFloat's own serialization, exact) and builds the
// matrix as before. Shares: derivatives by decreasing number of keys that need them, each to the least loaded share (the
// Taylor shift of a key's derivative is most of the math). The stores are read by every rank (each converts only its share);
// the template only by the owner.
PMP_File_Parse_Result
read_assemble(const fs::path &input_path, const int64_t max_num_poles,
              const bool should_parse_objective,
              const bool should_parse_normalization,
              const std::function<bool(size_t matrix_index)> &should_parse_matrix,
              const El::mpi::Comm &comm)
{
  // A continuum part: one matrix, no objective or normalization.
  PMP_File_Parse_Result result;
  result.num_matrices = 1;
  const int nranks = comm.Size(), rank = comm.Rank();
  const bool owns = should_parse_matrix(0);
  int owner = rank;
  if(nranks > 1)
    {
      const int nowners = El::mpi::AllReduce(owns ? 1 : 0, El::mpi::SUM, comm);
      ASSERT_EQUAL(nowners, 1, input_path, ": one rank of its group builds the matrix");
      owner = El::mpi::AllReduce(owns ? rank : nranks, El::mpi::MIN, comm);
    }
  else if(!owns)
    return result;
  const bool is_owner = rank == owner;
  const size_t nshares = nranks, share = (rank - owner + nranks) % nranks;

  const auto t0 = Clock::now();
  const Spec spec = read_spec(input_path);
  const Plan plan = read_plan(spec.plan_path, spec.plan_sha256, true);

  const mp_bitcnt_t prec = El::gmp::Precision() + 64;
  mpf_class tmp(0, prec);

  // The part's prefactors are the plan's.
  const Damped_Rational &prefactor = plan.prefactor.value();
  const std::optional<Damped_Rational> &reduced_prefactor = plan.reduced_prefactor;

  // The block's poles Q, and b = 12 - 8 sqrt(2)
  std::vector<mpf_class> Q;
  for(auto &q : prefactor.poles)
    {
      mpf_class f(0, prec);
      f = to_BigFloat(q).gmp_float;
      Q.push_back(f);
    }

  // The owner: the template. hyperion writes the chunks the plan assembles as zero chunks, which carry no poles, so the
  // template's prefactor has only the poles Q_t of the chunks it computed. Its entries are numerators over Q_t, a sub-multiset of
  // the full part's Q: each is multiplied by prod_{q in Q \ Q_t} (x - q), as hyperion's DR.sequence would have when it joined the
  // part's chunks. A full template has Q_t = Q and is used as it is.
  std::optional<Simple_Matrix<Polynomial_Vector>> tpolys;
  double t_template = 0;
  size_t nmissing = 0, nkept_checked = 0, nkept_zero = 0;
  if(is_owner)
    {
      std::vector<Raw_Matrix> raw;
      {
        Json_Raw_Template_Parser parser(
          [&raw](std::vector<Raw_Matrix> &&v) { raw = std::move(v); });
        parse_json(spec.template_path, parser);
      }
      ASSERT_EQUAL(raw.size(), 1, spec.template_path,
                   ": a continuum part has one matrix");
      ASSERT(raw[0].polynomials.has_value() && raw[0].prefactor.has_value(),
             spec.template_path, ": no polynomials or prefactor");
      tpolys.emplace(std::move(raw[0].polynomials).value());
      t_template = seconds_since(t0);
      ASSERT_EQUAL((*tpolys)(0, 0).size(), plan.slots, input_path,
                   ": the template's slot count against the plan's");

      const Damped_Rational &tp = raw[0].prefactor.value();
      auto close = [](const Boost_Float &x, const Boost_Float &y) {
        return abs(x - y) <= Boost_Float(1e-30) * (1 + abs(y));
      };
      ASSERT(close(tp.base, prefactor.base) && close(tp.constant, prefactor.constant),
             spec.template_path, ": the template's prefactor base or constant differs from the plan's (",
             spec.plan_path, ")");
      std::vector<bool> taken(Q.size(), false);
      for(auto &t : tp.poles)
        {
          mpf_class f(0, prec);
          f = to_BigFloat(t).gmp_float;
          size_t i = 0;
          for(; i < Q.size(); ++i)
            {
              if(taken[i])
                continue;
              tmp = abs(Q[i] - f);
              if(tmp <= 1e-30 * (1 + abs(f)))
                break;
            }
          ASSERT(i < Q.size(), spec.template_path, ": its prefactor pole ", t,
                 " is not among the full part's (", spec.plan_path, ")");
          taken[i] = true;
        }
      std::vector<mpf_class> missing;
      for(size_t i = 0; i < Q.size(); ++i)
        if(!taken[i])
          missing.push_back(Q[i]);
      nmissing = missing.size();
      if(!missing.empty())
        for(size_t i = 0; i < tpolys->Height(); ++i)
          for(size_t j = 0; j < tpolys->Width(); ++j)
            for(auto &p : (*tpolys)(i, j))
              {
                bool zero = true;
                for(auto &x : p.coefficients)
                  zero = zero && sgn(x.gmp_float) == 0;
                if(zero)
                  continue;
                Poly a;
                for(auto &x : p.coefficients)
                  {
                    a.emplace_back(0, prec);
                    a.back() = x.gmp_float;
                  }
                const Poly m = times_roots(a, missing, prec);
                p.coefficients.clear();
                for(auto &x : m)
                  {
                    El::BigFloat v;
                    v.gmp_float = x;
                    p.coefficients.push_back(v);
                  }
              }
      // Hyperion's rule and the plan's must agree: no chunk hyperion wrote as a zero chunk may hold an entry the plan keeps
      // from the template (a wrong SDP that still solves otherwise). A kept entry can be zero in a full part too (e.g. a
      // composite at a fixed internal Delta that vanishes: Z2Even_ParityOdd_0's chunk 5 at f1), so zeros alone prove nothing.
      // (The group's other ranks are stopped by pmp2sdp's MPI_Abort when this throws.)
      for(auto &k : plan.kept)
        {
          ASSERT(!spec.has_zero_chunks || spec.zero_chunks.count(k.chunk) == 0,
                 input_path, ": chunk ", k.chunk, " is a zero chunk in hyperion's part, but the plan keeps its entry (",
                 k.r, ",", k.c, ") from the template: hyperion's rule for the chunks it leaves to pmp2sdp and the plan's "
                 "disagree (", spec.plan_path, ")");
          bool nonzero = false;
          for(size_t slot = k.slot0; slot < k.slot0 + k.nderivs && !nonzero; ++slot)
            for(auto &x : (*tpolys)(k.r, k.c).at(slot).coefficients)
              nonzero = nonzero || sgn(x.gmp_float) != 0;
          if(!nonzero)
            ++nkept_zero;
          ++nkept_checked;
        }
    }
  const Boost_Float b = Boost_Float(12) - 8 * sqrt(Boost_Float(2));

  // Which derivatives each key needs, and the references (entry, slot k, coefficient) of each key
  struct Ref
  {
    size_t entry, k;
    mpf_class a;
  };
  std::vector<std::set<std::pair<long, long>>> wanted(plan.keys.size());
  std::vector<std::vector<Ref>> refs(plan.keys.size());
  for(size_t e = 0; e < plan.entries.size(); ++e)
    {
      const auto &entry = plan.entries[e];
      const auto &chunk = plan.chunks.at(entry.chunk);
      for(auto &[key, a] : entry.terms)
        {
          ASSERT(key < plan.keys.size());
          mpf_class af(0, prec);
          ASSERT(mpf_set_str(af.get_mpf_t(), a.c_str(), 10) == 0,
                 "coefficient ", a);
          for(size_t k = 0; k < chunk.derivs.size(); ++k)
            {
              wanted[key].insert(chunk.derivs[k]);
              refs[key].push_back({e, k, af});
            }
        }
    }

  // this rank's share of the derivatives (the same on every rank: from the plan alone)
  std::set<std::pair<long, long>> mine;
  {
    std::map<std::pair<long, long>, size_t> nkeys;
    for(size_t key = 0; key < plan.keys.size(); ++key)
      if(!refs[key].empty())
        for(auto &d : wanted[key])
          ++nkeys[d];
    std::vector<std::pair<size_t, std::pair<long, long>>> order;
    for(auto &[d, n] : nkeys)
      order.emplace_back(n, d);
    std::stable_sort(order.begin(), order.end(), [](const auto &x, const auto &y) {
      return x.first > y.first;
    });
    std::vector<size_t> load(nshares, 0);
    for(auto &[n, d] : order)
      {
        const size_t s = std::distance(load.begin(), std::min_element(load.begin(), load.end()));
        load[s] += n;
        if(s == share)
          mine.insert(d);
      }
  }

  // Accumulators: entry -> slot k -> pole group -> polynomial (this rank's derivatives only)
  std::vector<std::vector<std::map<size_t, Poly>>> acc(plan.entries.size());
  for(size_t e = 0; e < plan.entries.size(); ++e)
    acc[e].resize(plan.chunks.at(plan.entries[e].chunk).derivs.size());
  std::map<std::vector<bool>, size_t> group_of_mask;
  std::vector<std::vector<mpf_class>> group_roots;

  // sqrt(epsilon) of hyperion's precision: its chopCoefficients and numeratorAlmostZeroAt threshold
  mpf_class chop(1, prec);
  mpf_div_2exp(chop.get_mpf_t(), chop.get_mpf_t(), spec.chop_bits - 1);
  mpf_sqrt(chop.get_mpf_t(), chop.get_mpf_t());
  size_t ncancelled = 0;

  std::string magic;
  double t_read = 0, t_math = 0;
  size_t nfiles = 0, nbytes = 0;
  // Every rank parses every key (its poles number the pole groups in key order, as on one rank) and converts only its
  // share of the derivatives. The store files are read once per group: the keys go in batches of one per rank, rank s reads the
  // s-th key's files, and each key's files are then broadcast to the group (its ranks are on one node) in key order.
  std::vector<size_t> live;
  for(size_t key = 0; key < plan.keys.size(); ++key)
    if(!refs[key].empty())
      live.push_back(key);
  auto store_path = [&spec](const Key &K, const std::string &f) {
    const auto r = spec.roots.find(K.root);
    ASSERT(r != spec.roots.end(), spec.plan_path, ": the binding gives no root ", K.root);
    return r->second / f;
  };
  std::vector<std::vector<char>> own;
  for(size_t li = 0; li < live.size(); ++li)
    {
      const size_t key = live[li];
      const Key &K = plan.keys[key];
      const size_t batch = li - li % nshares, holder = li % nshares;
      const auto tr0 = Clock::now();
      if(li == batch)
        {
          own.clear();
          if(batch + share < live.size())
            for(auto &f : plan.keys[live[batch + share]].files)
              own.push_back(read_file(store_path(plan.keys[live[batch + share]], f)));
        }
      std::vector<std::vector<char>> bytes;
      if(nshares == 1)
        bytes = std::move(own);
      else
        {
          const int root = (owner + holder) % nranks;
          bytes.resize(K.files.size());
          for(size_t j = 0; j < K.files.size(); ++j)
            {
              unsigned long long n = holder == share ? own.at(j).size() : 0;
              MPI_Bcast(&n, 1, MPI_UNSIGNED_LONG_LONG, root, comm.comm);
              ASSERT(n < size_t(std::numeric_limits<int>::max()), K.files[j], ": ", n, " bytes");
              if(holder == share)
                bytes[j] = std::move(own[j]);
              else
                bytes[j].resize(n);
              MPI_Bcast(bytes[j].data(), int(n), MPI_BYTE, root, comm.comm);
            }
        }
      t_read += seconds_since(tr0);
      std::set<std::pair<long, long>> my_wanted;
      for(auto &d : wanted[key])
        if(mine.count(d) > 0)
          my_wanted.insert(d);
      const auto wit = spec.weights.find(K.group);
      ASSERT(wit != spec.weights.end(), input_path, ": no weights for node set ", K.group);
      const auto &w = wit->second;
      ASSERT_EQUAL(w.size(), K.files.size(), "key ", key, " of ",
                   spec.plan_path);
      // With an operator, the derivatives read from the store are the inputs of the rows of this rank's derivatives
      const Spec::Operator *op = nullptr;
      std::set<std::pair<long, long>> read_wanted = my_wanted;
      if(!K.op.empty())
        {
          const auto oit = spec.operators.find(K.op);
          ASSERT(oit != spec.operators.end(), input_path, ": no operator ", K.op, ", which key ", key, " of ",
                 spec.plan_path, " names");
          op = &oit->second;
          read_wanted.clear();
          for(auto &d : my_wanted)
            {
              const auto row = op->find(d);
              ASSERT(row != op->end(), input_path, ": operator ", K.op, " has no row for derivative (", d.first, ",",
                     d.second, ")");
              for(auto &term : row->second)
                read_wanted.insert(term.first);
            }
        }
      // the composite at each node point
      const auto tr = Clock::now();
      std::vector<Composite> nodes;
      for(size_t j = 0; j < K.files.size(); ++j)
        {
          const fs::path p = store_path(K, K.files[j]);
          ++nfiles;
          nbytes += bytes[j].size();
          nodes.push_back(read_composite(p, std::move(bytes[j]), read_wanted, prec, magic));
          ASSERT(nodes.back().poles == nodes.front().poles, p,
                 ": its poles differ from node 0's");
        }
      t_read += seconds_since(tr);
      const auto tm = Clock::now();
      // its shifted poles in Q; the rest of Q is its pole group
      const mpf_class s = to_mpf(K.shift, prec);
      std::vector<bool> used(Q.size(), false);
      std::vector<mpq_class> cancelled;
      for(auto &[p, occ] : nodes.front().poles)
        {
          const mpf_class ps = to_mpf(p, prec) - s;
          for(int64_t o = 0; o < occ; ++o)
            {
              size_t best = Q.size();
              for(size_t i = 0; i < Q.size(); ++i)
                if(!used[i])
                  {
                    tmp = Q[i] - ps;
                    if(abs(tmp) < 1e-30)
                      {
                        best = i;
                        break;
                      }
                  }
              if(best == Q.size())
                {
                  // Not in the part's prefactor: hyperion cancelled it (DR.cancelRightmostPoleZeros in getContinuumMat), so
                  // the numerator must almost vanish there. Checked and divided out below, per derivative.
                  cancelled.push_back(p);
                  continue;
                }
              used[best] = true;
            }
        }
      std::vector<bool> rest(Q.size());
      for(size_t i = 0; i < Q.size(); ++i)
        rest[i] = !used[i];
      auto [git, inserted]
        = group_of_mask.emplace(rest, group_roots.size());
      if(inserted)
        {
          group_roots.emplace_back();
          for(size_t i = 0; i < Q.size(); ++i)
            if(rest[i])
              group_roots.back().push_back(Q[i]);
        }
      const size_t group = git->second;
      if(my_wanted.empty())
        {
          t_math += seconds_since(tm);
          continue;
        }
      // b^s
      const Boost_Float s_boost
        = Boost_Float(K.shift.get_num().get_str())
          / Boost_Float(K.shift.get_den().get_str());
      mpf_class bs(0, prec);
      bs = to_BigFloat(pow(b, s_boost)).gmp_float;
      std::vector<mpf_class> wf;
      for(auto &q : w)
        wf.push_back(to_mpf(q, prec));
      // each derivative: T = b^s / (m! n!) * (sum_j w_j N_j)(x + s); with an operator M, M . (sum_j w_j N_j)
      const auto node_sum = [&](const std::pair<long, long> &d) {
        size_t len = 0;
        for(auto &nd : nodes)
          len = std::max(len, nd.numerator.at(d).size());
        Poly c(len, mpf_class(0, prec));
        for(size_t j = 0; j < nodes.size(); ++j)
          {
            const Poly &N = nodes[j].numerator.at(d);
            for(size_t i = 0; i < N.size(); ++i)
              {
                mpf_mul(tmp.get_mpf_t(), wf[j].get_mpf_t(),
                        N[i].get_mpf_t());
                mpf_add(c[i].get_mpf_t(), c[i].get_mpf_t(),
                        tmp.get_mpf_t());
              }
          }
        return c;
      };
      std::map<std::pair<long, long>, Poly> sums; // the node sums an operator's rows share
      if(op != nullptr)
        for(auto &d : read_wanted)
          sums[d] = node_sum(d);
      std::map<std::pair<long, long>, Poly> T;
      for(auto &d : my_wanted)
        {
          Poly c;
          if(op == nullptr)
            c = node_sum(d);
          else
            {
              mpf_class coef(0, prec);
              for(auto &[din, text] : op->at(d))
                {
                  ASSERT(mpf_set_str(coef.get_mpf_t(), text.c_str(), 10) == 0, input_path, ": operator ", K.op,
                         ": coefficient ", text);
                  const Poly &S = sums.at(din);
                  if(c.size() < S.size())
                    c.resize(S.size(), mpf_class(0, prec));
                  for(size_t i = 0; i < S.size(); ++i)
                    {
                      mpf_mul(tmp.get_mpf_t(), coef.get_mpf_t(), S[i].get_mpf_t());
                      mpf_add(c[i].get_mpf_t(), c[i].get_mpf_t(), tmp.get_mpf_t());
                    }
                }
            }
          // A numerator with no coefficients (every node's numerator at d is empty: an identically zero derivative) is the
          // zero polynomial, one coefficient 0: the pole cancellation below needs one.
          if(c.empty())
            c.emplace_back(0, prec);
          // Each cancelled pole p, as Bootstrap.Math.DampedRational.cancelPoleZeros: the numerator at p, divided by the
          // other denominator factors (p - p')^n there, must be below sqrt(eps) = 2^((1 - chop_bits)/2) in absolute value; then
          // the numerator is replaced by its quotient by (y - p) (Pol.quot). Here per composite and derivative (hyperion tests
          // the whole matrix of a continuum; a composite that passes alone passes in any sum).
          for(size_t ip = 0; ip < cancelled.size(); ++ip)
            {
              const mpf_class pf = to_mpf(cancelled[ip], prec);
              // synthetic division c = (y - p) q + r: b runs over q_{n-2}, ..., q_0 and ends at r = c(p); q_{i-1} is kept
              // in c[i], and c[0] is dropped after
              mpf_class r(0, prec);
              for(size_t i = c.size(); i-- > 0;)
                {
                  mpf_mul(tmp.get_mpf_t(), r.get_mpf_t(), pf.get_mpf_t());
                  mpf_add(r.get_mpf_t(), tmp.get_mpf_t(), c[i].get_mpf_t());
                  if(i > 0)
                    c[i] = r;
                }
              // hyperion's scale: the other denominator factors (p - p')^n at p
              mpf_class den(1, prec);
              for(auto &[p2, occ2] : nodes.front().poles)
                if(p2 != cancelled[ip])
                  {
                    tmp = to_mpf(cancelled[ip] - p2, prec);
                    for(int64_t o = 0; o < occ2; ++o)
                      den *= tmp;
                  }
              tmp = abs(r) / abs(den);
              ASSERT(tmp < chop, spec.plan_path, ": key ", key, ": pole ",
                     cancelled[ip].get_str(), " - shift is not in the "
                     "template's prefactor, and the numerator of derivative (",
                     d.first, ",", d.second, ") is not almost zero there: 2^",
                     log2_abs(tmp));
              c.erase(c.begin());
              if(c.empty())
                c.emplace_back(0, prec);
              ++ncancelled;
            }
          taylor_shift(c, s, tmp);
          mpz_class fm, fn;
          mpz_fac_ui(fm.get_mpz_t(), d.first);
          mpz_fac_ui(fn.get_mpz_t(), d.second);
          mpf_class scale(0, prec);
          mpf_set_z(scale.get_mpf_t(), mpz_class(fm * fn).get_mpz_t());
          mpf_div(scale.get_mpf_t(), bs.get_mpf_t(), scale.get_mpf_t());
          for(auto &x : c)
            mpf_mul(x.get_mpf_t(), x.get_mpf_t(), scale.get_mpf_t());
          T[d] = std::move(c);
        }
      nodes.clear();
      for(auto &ref : refs[key])
        {
          const auto &d
            = plan.chunks.at(plan.entries[ref.entry].chunk).derivs[ref.k];
          if(mine.count(d) == 0)
            continue;
          const Poly &t = T.at(d);
          Poly &out = acc[ref.entry][ref.k][group];
          if(out.size() < t.size())
            out.resize(t.size(), mpf_class(0, prec));
          for(size_t i = 0; i < t.size(); ++i)
            {
              mpf_mul(tmp.get_mpf_t(), ref.a.get_mpf_t(), t[i].get_mpf_t());
              mpf_add(out[i].get_mpf_t(), out[i].get_mpf_t(),
                      tmp.get_mpf_t());
            }
        }
      t_math += seconds_since(tm);
    }

  // P = sum_groups acc * prod(rest of Q), chopped as hyperion writes it: this rank's slots
  const auto tf = Clock::now();
  std::vector<std::vector<std::optional<Polynomial>>> built(plan.entries.size());
  for(size_t e = 0; e < plan.entries.size(); ++e)
    {
      const auto &chunk = plan.chunks.at(plan.entries[e].chunk);
      built[e].resize(chunk.derivs.size());
      for(size_t k = 0; k < chunk.derivs.size(); ++k)
        {
          if(mine.count(chunk.derivs[k]) == 0)
            continue;
          Poly P;
          for(auto &[g, a] : acc[e][k])
            {
              const Poly term = times_roots(a, group_roots[g], prec);
              if(P.size() < term.size())
                P.resize(term.size(), mpf_class(0, prec));
              for(size_t i = 0; i < term.size(); ++i)
                P[i] += term[i];
            }
          acc[e][k].clear();
          while(!P.empty() && abs(P.back()) <= chop)
            P.pop_back();
          Polynomial out;
          out.coefficients.clear();
          for(auto &x : P)
            {
              El::BigFloat v;
              v.gmp_float = x;
              out.coefficients.push_back(v);
            }
          if(out.coefficients.empty())
            out.coefficients.emplace_back(0);
          built[e][k] = std::move(out);
        }
    }
  const double t_finish_own = seconds_since(tf);

  // The other ranks' slots to the owner: (entry, k, number of coefficients, coefficients) each, in El::BigFloat's
  // serialization (its limbs: exact). Their timings and counts come with them.
  double t_read_max = t_read, t_math_max = t_math, t_finish_max = t_finish_own;
  size_t nslots_recv = 0;
  if(nranks > 1)
    {
      const auto tg = Clock::now();
      const size_t bf_size = El::BigFloat().SerializedSize();
      std::vector<El::byte> buf;
      auto put = [&buf](const void *p, size_t n) {
        const auto *c = static_cast<const El::byte *>(p);
        buf.insert(buf.end(), c, c + n);
      };
      if(!is_owner)
        {
          for(size_t e = 0; e < built.size(); ++e)
            for(size_t k = 0; k < built[e].size(); ++k)
              if(built[e][k].has_value())
                {
                  const auto &cs = built[e][k]->coefficients;
                  const uint64_t h[3] = {e, k, cs.size()};
                  put(h, sizeof h);
                  const size_t at = buf.size();
                  buf.resize(at + cs.size() * bf_size);
                  for(size_t i = 0; i < cs.size(); ++i)
                    cs[i].Serialize(buf.data() + at + i * bf_size);
                }
        }
      const double times[3] = {t_read, t_math, t_finish_own};
      double tmax[3];
      MPI_Reduce(times, tmax, 3, MPI_DOUBLE, MPI_MAX, owner, comm.comm);
      unsigned long long sent = ncancelled, total_cancelled = 0;
      MPI_Reduce(&sent, &total_cancelled, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, owner, comm.comm);
      ASSERT(buf.size() < size_t(std::numeric_limits<int>::max()), input_path, ": a share of ", buf.size(), " bytes");
      const int nsend = buf.size();
      std::vector<int> counts(is_owner ? nranks : 0), displs(is_owner ? nranks : 0);
      MPI_Gather(&nsend, 1, MPI_INT, counts.data(), 1, MPI_INT, owner, comm.comm);
      std::vector<El::byte> all;
      if(is_owner)
        {
          size_t total = 0;
          for(int r = 0; r < nranks; ++r)
            {
              displs[r] = total;
              total += counts[r];
            }
          ASSERT(total < size_t(std::numeric_limits<int>::max()), input_path, ": shares of ", total, " bytes");
          all.resize(total);
        }
      MPI_Gatherv(buf.data(), nsend, MPI_BYTE, all.data(), counts.data(), displs.data(), MPI_BYTE, owner, comm.comm);
      if(is_owner)
        {
          t_read_max = tmax[0];
          t_math_max = tmax[1];
          t_finish_max = tmax[2];
          ncancelled = total_cancelled;
          size_t pos = 0;
          while(pos < all.size())
            {
              uint64_t h[3];
              ASSERT(pos + sizeof h <= all.size(), input_path, ": a truncated share");
              std::memcpy(h, all.data() + pos, sizeof h);
              pos += sizeof h;
              ASSERT(h[0] < built.size() && h[1] < built[h[0]].size() && !built[h[0]][h[1]].has_value(),
                     input_path, ": a share's slot (", h[0], ",", h[1], ") is out of range or built twice");
              ASSERT(pos + h[2] * bf_size <= all.size(), input_path, ": a truncated share");
              Polynomial out;
              out.coefficients.resize(h[2]);
              for(size_t i = 0; i < h[2]; ++i)
                out.coefficients[i].Deserialize(all.data() + pos + i * bf_size);
              pos += h[2] * bf_size;
              built[h[0]][h[1]] = std::move(out);
              ++nslots_recv;
            }
        }
      t_finish_max += seconds_since(tg);
      if(!is_owner)
        return result;
    }

  // Into a copy of the template's matrix, against the template's entry: the largest coefficient difference relative to its
  // largest coefficient
  const auto tf2 = Clock::now();
  Simple_Matrix<Polynomial_Vector> polys = *tpolys;
  double worst = -std::numeric_limits<double>::infinity();
  size_t nslots = 0, ndegree = 0, nzero_template = 0;
  for(size_t e = 0; e < plan.entries.size(); ++e)
    {
      const auto &entry = plan.entries[e];
      const auto &chunk = plan.chunks.at(entry.chunk);
      for(size_t k = 0; k < chunk.derivs.size(); ++k)
        {
          ASSERT(built[e][k].has_value(), input_path, ": slot (", e, ",", k, ") was built by no rank");
          const Polynomial &out = built[e][k].value();
          const size_t slot = chunk.slot0 + k;
          const Polynomial &tp = (*tpolys)(entry.r, entry.c).at(slot);
          if(tp.degree() != out.degree())
            ++ndegree;
          mpf_class num(0, prec), den(0, prec);
          for(size_t i = 0;
              i < std::max(tp.coefficients.size(), out.coefficients.size());
              ++i)
            {
              mpf_class a(0, prec), t(0, prec);
              if(i < out.coefficients.size())
                a = out.coefficients[i].gmp_float;
              if(i < tp.coefficients.size())
                t = tp.coefficients[i].gmp_float;
              tmp = abs(a - t);
              if(tmp > num)
                num = tmp;
              tmp = abs(t);
              if(tmp > den)
                den = tmp;
            }
          if(sgn(den) == 0)
            ++nzero_template;
          else if(sgn(num) != 0)
            worst = std::max(worst, log2_abs(num) - log2_abs(den));
          polys(entry.r, entry.c).at(slot) = out;
          polys(entry.c, entry.r).at(slot) = out;
          ++nslots;
        }
    }
  built.clear();
  const double t_finish = t_finish_max + seconds_since(tf2);

  // Built as Json_Positive_Matrix_With_Prefactor_Parser::get_result builds a matrix that gives no maxNumPoles, sample points,
  // scalings or bilinear basis (the template has none: its parser refuses other keys).
  const int64_t num_poles = max_num_poles < 0
                              ? std::numeric_limits<int64_t>::max()
                              : max_num_poles;
  auto max_degree = [](const Simple_Matrix<Polynomial_Vector> &m) {
    int64_t d = 0;
    for(size_t i = 0; i < m.Height(); ++i)
      for(size_t j = 0; j < m.Width(); ++j)
        for(auto &p : m(i, j))
          d = std::max(d, p.degree());
    return d;
  };
  const int64_t degree_template = max_degree(*tpolys),
                degree = max_degree(polys);
  result.parsed_matrices.emplace(
    0, Polynomial_Vector_Matrix(polys, prefactor, reduced_prefactor,
                                num_poles,
                                std::nullopt, std::nullopt, std::nullopt,
                                std::nullopt));
  const size_t samples = result.parsed_matrices.at(0).sample_points.size();

  // With a group of several ranks, "stores" and "math" are the largest over its ranks, and "finish" includes the gather.
  std::ostringstream os;
  os << "assembled " << plan.name << ": " << nslots << " slots ("
     << plan.entries.size() << " entries, r<=c) from " << plan.keys.size()
     << " keys, " << nfiles << " store files (" << nbytes / 1048576
     << " MiB), " << group_roots.size() << " pole groups, " << ncancelled
     << " (key, derivative) pole cancellations; against the template: "
     << "worst log2 |diff|/|coeffs| = " << worst << ", degree differs in "
     << ndegree << ", zero template slots " << nzero_template
     << "; prefactor the plan's, " << nmissing
     << " poles multiplied into the template, " << nkept_checked << " kept entries ("
     << nkept_zero << " zero in the template), "
     << (spec.has_zero_chunks ? std::to_string(spec.zero_chunks.size()) : std::string("no list of"))
     << " zero chunks"
     << "; seconds: template " << t_template << ", stores " << t_read_max
     << ", math " << t_math_max << ", finish " << t_finish << ", total "
     << seconds_since(t0) << "; degree " << degree << " (template "
     << degree_template << "), sample points " << samples << "; ranks "
     << nranks << " (" << nslots_recv << " slots from the others; owner: stores " << t_read << ", math " << t_math
     << ")\n";
  std::cout << os.str() << std::flush;
  return result;
}
