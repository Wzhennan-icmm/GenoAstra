// Code shared by the minimap2 and Winnowmap2 engines (mm2_engine.cc and
// wm2_engine.cc). Included after the headers of the engine, so the types
// (mm_idxopt_t, mm_mapopt_t...) are those of the engine. Everything here
// has internal linkage or is a template on the engine types: no one
// definition rule conflict between the two engines.

#include <cstdlib>
#include <cstring>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

// Split an option string into tokens (white space separated)
inline std::vector<std::string> tokenize(const std::string& s) {
  std::istringstream is(s);
  std::vector<std::string> res;
  std::string tok;
  while(is >> tok) res.push_back(tok);
  return res;
}

inline long parse_num(const std::string& s) {
  // Accept K, M, G suffixes like minimap2
  char*        end;
  const double x = strtod(s.c_str(), &end);
  double       m = 1;
  if(*end == 'k' || *end == 'K') m = 1e3;
  else if(*end == 'm' || *end == 'M') m = 1e6;
  else if(*end == 'g' || *end == 'G') m = 1e9;
  else if(*end != '\0') throw std::runtime_error("invalid number '" + s + "'");
  return (long)(x * m + .499);
}

// Parse "a[,b]"
inline void parse_pair(const std::string& s, long& a, long& b, bool& has_b) {
  const auto c = s.find(',');
  a = parse_num(s.substr(0, c));
  has_b = c != std::string::npos;
  if(has_b) b = parse_num(s.substr(c + 1));
}

// Extra options with the minimap2 command line syntax. Supported:
//   -k -w -N -p -m -n -g -r -z -A -B -O -E -s --secondary=no
template<typename IOPT, typename MOPT, typename SetBwLong>
void apply_extra(IOPT& io, MOPT& mo, const std::string& extra, SetBwLong set_bw_long, uint64_t no_2nd_flag) {
  const auto toks = tokenize(extra);
  for(size_t i = 0; i < toks.size(); ++i) {
    const std::string& o = toks[i];
    if(o == "--secondary=no") { mo.flag |= no_2nd_flag; continue; }
    if(o == "--secondary=yes") { mo.flag &= ~no_2nd_flag; continue; }
    if(o.size() != 2 || o[0] != '-')
      throw std::runtime_error("unsupported engine option '" + o + "'");
    if(i + 1 >= toks.size())
      throw std::runtime_error("missing value for engine option '" + o + "'");
    const std::string& v = toks[++i];
    long a, b; bool hb;
    switch(o[1]) {
    case 'k': io.k = parse_num(v); break;
    case 'w': io.w = parse_num(v); break;
    case 'N': mo.best_n = parse_num(v); break;
    case 'f': {             // repetitive minimizers: top fraction (< 1) or count (>= 1)
      const double f = atof(v.c_str());
      if(f >= 1.0) mo.mid_occ = (int32_t)f;
      else { mo.mid_occ_frac = (float)f; mo.mid_occ = 0; }
      break;
    }
    case 'p': mo.pri_ratio = atof(v.c_str()); break;
    case 'm': mo.min_chain_score = parse_num(v); break;
    case 'n': mo.min_cnt = parse_num(v); break;
    case 'g': mo.max_gap = parse_num(v); break;
    case 's': mo.min_dp_max = parse_num(v); break;
    case 'A': mo.a = parse_num(v); break;
    case 'B': mo.b = parse_num(v); break;
    case 'r': parse_pair(v, a, b, hb); mo.bw = a; if(hb) set_bw_long(mo, b); break;
    case 'z': parse_pair(v, a, b, hb); mo.zdrop = a; mo.zdrop_inv = hb ? b : a; break;
    case 'O': parse_pair(v, a, b, hb); mo.q = a; mo.q2 = hb ? b : a; break;
    case 'E': parse_pair(v, a, b, hb); mo.e = a; mo.e2 = hb ? b : a; break;
    default:
      throw std::runtime_error("unsupported engine option '" + o + "'");
    }
  }
}

// Convert a hit of the engine to the engine independent representation
template<typename REG>
mummer::alt::hit make_hit(const REG& r) {
  mummer::alt::hit h;
  h.rid     = r.rid;
  h.rs      = r.rs;
  h.re      = r.re;
  h.qs      = r.qs;
  h.qe      = r.qe;
  h.rev     = r.rev;
  h.primary = r.id == r.parent;
  h.mapq    = r.mapq;
  if(r.p)
    h.cigar.assign(r.p->cigar, r.p->cigar + r.p->n_cigar);
  return h;
}

} // namespace
