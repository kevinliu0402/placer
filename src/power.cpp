#include "power.h"

#include <algorithm>
#include <cctype>
#include <stdexcept>

namespace pl {

namespace {

// SAIF tokens: "(", ")", and words. A backslash escapes the next character
// (kept, with the backslash, in the word). Quotes delimit strings.
class SaifLexer {
 public:
  SaifLexer(const std::string& t, const std::string& f) : s_(t), file_(f) {}
  bool done() {
    skip();
    return i_ >= s_.size();
  }
  std::string next() {
    skip();
    if (i_ >= s_.size()) throw std::runtime_error(file_ + ": unexpected end of SAIF");
    char c = s_[i_];
    if (c == '(' || c == ')') return std::string(1, s_[i_++]);
    std::string w;
    if (c == '"') {
      size_t e = s_.find('"', i_ + 1);
      if (e == std::string::npos) throw std::runtime_error(file_ + ": unterminated string");
      w = s_.substr(i_ + 1, e - i_ - 1);
      i_ = e + 1;
      return w;
    }
    while (i_ < s_.size()) {
      c = s_[i_];
      if (c == '\\' && i_ + 1 < s_.size()) {
        w += c;
        w += s_[i_ + 1];
        i_ += 2;
        continue;
      }
      if (std::isspace(static_cast<unsigned char>(c)) || c == '(' || c == ')') break;
      w += c;
      ++i_;
    }
    return w;
  }
  std::string peek() {
    size_t k = i_;
    std::string w = next();
    i_ = k;
    return w;
  }
  void skip_list() {  // after "(": up to and including the matching ")"
    int depth = 1;
    while (depth > 0) {
      std::string t = next();
      if (t == "(") ++depth;
      else if (t == ")") --depth;
    }
  }
  const std::string& file() const { return file_; }

 private:
  void skip() {
    while (i_ < s_.size()) {
      if (std::isspace(static_cast<unsigned char>(s_[i_]))) {
        ++i_;
      } else if (s_.compare(i_, 2, "/*") == 0) {
        size_t e = s_.find("*/", i_ + 2);
        i_ = e == std::string::npos ? s_.size() : e + 2;
      } else if (s_.compare(i_, 2, "//") == 0) {
        size_t e = s_.find('\n', i_);
        i_ = e == std::string::npos ? s_.size() : e + 1;
      } else {
        break;
      }
    }
  }
  const std::string& s_;
  std::string file_;
  size_t i_ = 0;
};

double number(const std::string& w, const std::string& file) {
  try {
    size_t k = 0;
    double v = std::stod(w, &k);
    if (k == w.size()) return v;
  } catch (const std::exception&) {
  }
  throw std::runtime_error(file + ": expected a number in SAIF, got '" + w + "'");
}

// time unit in ns ("ns" -> 1, "ps" -> 1e-3)
double unit_ns(const std::string& u, const std::string& file) {
  static const std::pair<const char*, double> units[] = {{"fs", 1e-6}, {"ps", 1e-3}, {"ns", 1},
                                                         {"us", 1e3},  {"ms", 1e6},  {"s", 1e9}};
  for (const auto& p : units)
    if (u == p.first) return p.second;
  throw std::runtime_error(file + ": unknown SAIF time unit '" + u + "'");
}

std::string join(const std::vector<std::string>& path, size_t from) {
  std::string r;
  for (size_t k = from; k < path.size(); ++k) r += (r.empty() ? "" : "/") + path[k];
  return r;
}

struct SaifReader {
  SaifLexer& lx;
  std::vector<std::string> scope;  // wanted instance path; empty = first with nets
  bool auto_scope = false;
  Activity act;
  double timescale = 1, duration = 0;

  bool in_scope(const std::vector<std::string>& path) const {
    if (path.size() < scope.size()) return false;
    return std::equal(scope.begin(), scope.end(), path.begin());
  }
  // after "(": a list whose head is the next token
  void list(std::vector<std::string>& path) {
    std::string head = lx.next();
    if (head == "INSTANCE") {
      std::string name;
      while (lx.peek() != "(" && lx.peek() != ")") name = lx.next();  // [cell type] instance name
      path.push_back(def_unescape(name));
      while (true) {
        std::string t = lx.next();
        if (t == ")") break;
        if (t == "(") list(path);
      }
      path.pop_back();
    } else if (head == "NET") {
      if (auto_scope && scope.empty()) scope = path;
      while (true) {
        std::string t = lx.next();
        if (t == ")") break;
        if (t == "(") net(path);
      }
    } else if (head == "TIMESCALE") {
      std::string a = lx.next();
      size_t k = 0;
      while (k < a.size() && (std::isdigit(static_cast<unsigned char>(a[k])) || a[k] == '.')) ++k;
      double v = number(a.substr(0, k), lx.file());
      std::string u = k < a.size() ? a.substr(k) : lx.next();
      timescale = v * unit_ns(u, lx.file());
      if (lx.next() != ")") throw std::runtime_error(lx.file() + ": bad TIMESCALE");
    } else if (head == "DURATION") {
      duration = number(lx.next(), lx.file());
      if (lx.next() != ")") throw std::runtime_error(lx.file() + ": bad DURATION");
    } else if (head == "(") {
      lx.skip_list();
      lx.skip_list();
    } else if (head != ")") {
      lx.skip_list();
    }
  }
  // after "(" inside NET: (name (T0 n) (T1 n) (TC n) ...)
  void net(const std::vector<std::string>& path) {
    std::string name = def_unescape(lx.next());
    double tc = -1;
    while (true) {
      std::string t = lx.next();
      if (t == ")") break;
      if (t != "(") continue;
      std::string k = lx.next();
      if (k == "TC") {
        tc = number(lx.next(), lx.file());
        if (lx.next() != ")") throw std::runtime_error(lx.file() + ": bad TC");
      } else if (k != ")") {
        lx.skip_list();
      }
    }
    if (tc < 0 || scope.empty() || !in_scope(path)) return;
    std::string rel = join(path, scope.size());
    act.toggles[rel.empty() ? name : rel + "/" + name] = tc;
  }
};

}  // namespace

double Activity::rate(const std::string& net) const {
  auto it = toggles.find(net);
  if (it == toggles.end() || duration <= 0) return -1;
  return it->second / duration;
}

Activity read_saif(const std::string& text, const std::string& scope, const std::string& file) {
  SaifLexer lx(text, file);
  SaifReader r{lx, {}, scope.empty(), {}, 1, 0};
  std::string part;
  for (char c : scope) {
    if (c == '/' || c == '.') {
      if (!part.empty()) r.scope.push_back(part);
      part.clear();
    } else {
      part += c;
    }
  }
  if (!part.empty()) r.scope.push_back(part);
  if (lx.next() != "(" || lx.next() != "SAIFILE") throw std::runtime_error(file + ": not a SAIF file");
  std::vector<std::string> path;
  while (true) {
    std::string t = lx.next();
    if (t == ")") break;
    if (t == "(") r.list(path);
  }
  if (r.duration <= 0) throw std::runtime_error(file + ": SAIF has no DURATION");
  if (r.act.toggles.empty()) throw std::runtime_error(file + ": no nets under the SAIF scope '" + scope + "'");
  r.act.duration = r.duration * r.timescale;
  return r.act;
}

std::vector<bool> clock_nets(const Db& db, const Lef& lef, const Def& def) {
  std::vector<bool> clk(db.nets.size(), false);
  for (size_t n = 0; n < db.nets.size(); ++n)
    for (int p : db.nets[n].pins) {
      const Pin& pin = db.pins[size_t(p)];
      const Cell& c = db.cells[size_t(pin.cell)];
      if (pin.name.empty() || c.comp < 0) continue;
      auto m = lef.macros.find(def.comps[size_t(c.comp)].macro);
      if (m == lef.macros.end()) continue;
      int k = m->second.pin_index(pin.name);
      if (k >= 0 && m->second.pins[size_t(k)].clock) {
        clk[n] = true;
        break;
      }
    }
  return clk;
}

PowerWeights set_power_weights(Db& db, const Lef& lef, const Def& def, const Activity& act, double beta,
                               double w_max) {
  PowerWeights pw;
  pw.rate.assign(db.nets.size(), 0);
  std::vector<bool> clk = clock_nets(db, lef, def);
  std::vector<double> r(db.nets.size(), -1);
  double sum = 0;
  for (size_t n = 0; n < db.nets.size(); ++n) {
    if (clk[n]) {
      ++pw.clock;
      continue;
    }
    r[n] = act.rate(def_unescape(db.nets[n].name));
    if (r[n] < 0) {
      ++pw.missing;
      continue;
    }
    ++pw.matched;
    sum += r[n];
    pw.rate[n] = r[n];
  }
  pw.mean_rate = pw.matched ? sum / pw.matched : 0;
  if (pw.mean_rate <= 0) throw std::runtime_error("no switching activity on any net of the design");
  for (size_t n = 0; n < db.nets.size(); ++n) {
    if (r[n] < 0) continue;  // clock nets and nets without activity keep their weight
    double w = std::min((1 - beta) + beta * r[n] / pw.mean_rate, w_max);
    db.nets[n].weight *= w;
    pw.max_weight = std::max(pw.max_weight, w);
  }
  return pw;
}

double switched_wirelength(const Db& db, const std::vector<double>& rate) {
  double s = 0;
  for (size_t n = 0; n < db.nets.size() && n < rate.size(); ++n)
    if (rate[n] > 0) s += rate[n] * db.net_hpwl(int(n));
  return s / double(db.dbu);
}

}  // namespace pl
