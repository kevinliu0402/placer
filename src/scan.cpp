#include "scan.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

namespace pl {

namespace {

// Whitespace tokens with '(', ')' and ';' split off.
std::vector<std::string> tokens(const std::string& text) {
  std::vector<std::string> t;
  std::string cur;
  auto flush = [&]() {
    if (!cur.empty()) t.push_back(cur), cur.clear();
  };
  for (size_t i = 0; i < text.size(); ++i) {
    char c = text[i];
    if (c == '#' && cur.empty()) {  // comment to end of line
      while (i < text.size() && text[i] != '\n') ++i;
      continue;
    }
    if (c == '\\' && i + 1 < text.size()) {  // escaped character stays in the name
      cur += c;
      cur += text[++i];
    } else if (std::isspace(static_cast<unsigned char>(c))) {
      flush();
    } else if (c == '(' || c == ')' || c == ';') {
      flush();
      t.push_back(std::string(1, c));
    } else {
      cur += c;
    }
  }
  flush();
  return t;
}

struct P {
  double x, y;
};
double dist(P a, P b) { return std::abs(a.x - b.x) + std::abs(a.y - b.y); }

}  // namespace

ScanDef read_scandef(const std::string& text, const std::string& file) {
  std::vector<std::string> t = tokens(text);
  ScanDef s;
  size_t i = 0;
  auto err = [&](const std::string& m) { throw std::runtime_error(file + ": " + m); };
  auto need = [&](size_t k) {
    if (i + k > t.size()) err("unexpected end of file");
  };
  while (i < t.size() && t[i] != "SCANCHAINS") {
    if (t[i] == "DESIGN" && i + 1 < t.size()) s.design = t[i + 1];
    ++i;
  }
  if (i == t.size()) err("no SCANCHAINS section");
  i += 2;  // SCANCHAINS n
  if (i < t.size() && t[i] == ";") ++i;
  // ( IN pin ) ( OUT pin ) after a flop name, or after COMMONSCANPINS
  auto pins = [&](std::string& in, std::string& out) {
    while (i < t.size() && t[i] == "(") {
      need(4);
      std::string dir = t[i + 1], pin = t[i + 2];
      if (t[i + 3] != ")") err("bad scan pin list near " + pin);
      if (dir == "IN") in = pin;
      else if (dir == "OUT") out = pin;
      i += 4;
    }
  };
  while (i < t.size() && t[i] != "END") {
    if (t[i] != "-") err("expected '-' at " + t[i]);
    need(2);
    ScanChain ch;
    ch.name = t[i + 1];
    i += 2;
    std::string common_in, common_out;
    while (i < t.size() && t[i] != ";") {
      if (t[i] != "+") err("expected '+' in chain " + ch.name + " at " + t[i]);
      need(2);
      std::string k = t[i + 1];
      i += 2;
      if (k == "START" || k == "STOP") {
        need(2);
        std::string comp = t[i], pin = t[i + 1];
        i += 2;
        if (k == "START") ch.start_comp = comp, ch.start_pin = pin;
        else ch.stop_comp = comp, ch.stop_pin = pin;
      } else if (k == "COMMONSCANPINS") {
        pins(common_in, common_out);
      } else if (k == "FLOATING" || k == "ORDERED") {
        std::vector<ScanFlop> group;
        while (i < t.size() && t[i] != "+" && t[i] != ";") {
          ScanFlop f{t[i++], common_in, common_out};
          pins(f.in_pin, f.out_pin);
          if (f.in_pin.empty() || f.out_pin.empty()) err("flop " + f.comp + " has no scan pins");
          group.push_back(f);
        }
        if (k == "FLOATING") ch.floating.insert(ch.floating.end(), group.begin(), group.end());
        else ch.ordered.push_back(group);
      } else if (k == "PARTITION") {
        need(1);
        ch.partition = t[i++];
        if (i + 1 < t.size() && t[i] == "MAXBITS") ch.maxbits = std::stoi(t[i + 1]), i += 2;
      } else {  // unknown option: skip to the next '+' or ';'
        while (i < t.size() && t[i] != "+" && t[i] != ";") ++i;
      }
    }
    if (i == t.size()) err("chain " + ch.name + " not terminated");
    ++i;  // ;
    if (ch.start_comp.empty() || ch.stop_comp.empty()) err("chain " + ch.name + " has no START or STOP");
    s.chains.push_back(std::move(ch));
  }
  return s;
}

std::string write_scandef(const ScanDef& s) {
  std::ostringstream o;
  o << "VERSION 5.5 ;\nNAMESCASESENSITIVE ON ;\nDIVIDERCHAR \"/\" ;\nBUSBITCHARS \"[]\" ;\n";
  o << "DESIGN " << s.design << " ;\n\nSCANCHAINS " << s.chains.size() << " ;\n\n";
  auto flop = [&](const ScanFlop& f) {
    o << "    " << def_unescape(f.comp) << " ( IN " << f.in_pin << " ) ( OUT " << f.out_pin << " )\n";
  };
  for (const ScanChain& c : s.chains) {
    o << "- " << c.name << "\n  + START " << def_unescape(c.start_comp) << " " << c.start_pin << "\n";
    if (!c.floating.empty()) {
      o << "  + FLOATING\n";
      for (const ScanFlop& f : c.floating) flop(f);
    }
    for (const auto& g : c.ordered) {
      o << "  + ORDERED\n";
      for (const ScanFlop& f : g) flop(f);
    }
    if (!c.partition.empty()) {
      o << "  + PARTITION " << c.partition;
      if (c.maxbits >= 0) o << " MAXBITS " << c.maxbits;
      o << "\n";
    }
    o << "  + STOP " << def_unescape(c.stop_comp) << " " << c.stop_pin << " ;\n\n";
  }
  o << "END SCANCHAINS\n\nEND DESIGN\n";
  return o.str();
}

namespace {

P end_point(const Db& db, const Scan::End& e) {
  const Cell& c = db.cells[size_t(e.cell)];
  return {c.x + e.dx, c.y + (c.flip ? c.h - e.dy : e.dy)};
}
P flop_in(const Db& db, const Scan::Flop& f) {
  const Cell& c = db.cells[size_t(f.cell)];
  return {c.x + f.in_dx, c.y + (c.flip ? c.h - f.in_dy : f.in_dy)};
}
P flop_out(const Db& db, const Scan::Flop& f) {
  const Cell& c = db.cells[size_t(f.cell)];
  return {c.x + f.out_dx, c.y + (c.flip ? c.h - f.out_dy : f.out_dy)};
}

// Entry and exit points and internal length of a block.
struct Blk {
  P in, out;
  double inner = 0;
};
Blk block(const Db& db, const Scan& s, const std::vector<int>& b) {
  Blk r{flop_in(db, s.flops[size_t(b.front())]), flop_out(db, s.flops[size_t(b.back())]), 0};
  for (size_t k = 0; k + 1 < b.size(); ++k)
    r.inner += dist(flop_out(db, s.flops[size_t(b[k])]), flop_in(db, s.flops[size_t(b[k + 1])]));
  return r;
}

}  // namespace

double Scan::chain_length(const Db& db, int k) const {
  const ChainOrder& o = order[size_t(k)];
  P cur = end_point(db, start[size_t(k)]);
  double len = 0;
  for (const auto& b : o.blocks) {
    Blk x = block(db, *this, b);
    len += dist(cur, x.in) + x.inner;
    cur = x.out;
  }
  return len + dist(cur, end_point(db, stop[size_t(k)]));
}

double Scan::total_length(const Db& db) const {
  double s = 0;
  for (size_t k = 0; k < order.size(); ++k) s += chain_length(db, int(k));
  return s;
}

Scan build_scan(const Lef& lef, const Def& def, const Db& db, ScanDef sd) {
  Scan s;
  match_names(sd, def);
  s.def = std::move(sd);
  const double u = double(def.dbu);
  std::unordered_map<std::string, int> comp_cell, port_cell;
  for (size_t c = 0; c < db.cells.size(); ++c) {
    const Cell& x = db.cells[c];
    if (x.comp >= 0) comp_cell[x.name] = int(c);
    else if (x.w == 0 && x.h == 0) port_cell[x.name] = int(c);
  }
  auto macro_pin = [&](int cell, const std::string& pin, double& dx, double& dy) {
    const DefComp& m = def.comps[size_t(db.cells[size_t(cell)].comp)];
    const Macro& mac = lef.macros.at(m.macro);
    int pi = mac.pin_index(pin);
    if (pi < 0) throw std::runtime_error("scan: " + m.name + " (" + m.macro + ") has no pin " + pin);
    dx = std::round(mac.pins[size_t(pi)].x * u);
    dy = std::round(mac.pins[size_t(pi)].y * u);
  };
  auto end = [&](const std::string& comp, const std::string& pin) {
    Scan::End e;
    if (comp == "PIN") {
      auto it = port_cell.find(pin);
      if (it == port_cell.end()) throw std::runtime_error("scan: no I/O pin " + pin);
      e.cell = it->second;
    } else {
      auto it = comp_cell.find(comp);
      if (it == comp_cell.end()) throw std::runtime_error("scan: no component " + comp);
      e.cell = it->second;
      macro_pin(e.cell, pin, e.dx, e.dy);
    }
    return e;
  };
  // "comp/pin" -> net index
  std::unordered_map<std::string, int> net_of;
  for (size_t n = 0; n < def.nets.size(); ++n)
    for (const DefConn& k : def.nets[n].conns) net_of[k.comp + "/" + k.pin] = int(n);

  for (size_t k = 0; k < s.def.chains.size(); ++k) {
    const ScanChain& ch = s.def.chains[k];
    s.start.push_back(end(ch.start_comp, ch.start_pin));
    s.stop.push_back(end(ch.stop_comp, ch.stop_pin));
    // flops of this chain; group id per flop (-1 floating, g for ORDERED group g)
    std::vector<int> ids, group;
    auto add = [&](const ScanFlop& f, int g) {
      auto it = comp_cell.find(f.comp);
      if (it == comp_cell.end()) throw std::runtime_error("scan: chain " + ch.name + ": no component " + f.comp);
      Scan::Flop x;
      x.cell = it->second;
      x.names = f;
      macro_pin(x.cell, f.in_pin, x.in_dx, x.in_dy);
      macro_pin(x.cell, f.out_pin, x.out_dx, x.out_dy);
      ids.push_back(int(s.flops.size()));
      group.push_back(g);
      s.flops.push_back(x);
    };
    for (const ScanFlop& f : ch.floating) add(f, -1);
    for (size_t g = 0; g < ch.ordered.size(); ++g)
      for (const ScanFlop& f : ch.ordered[g]) add(f, int(g));

    // trace the stitch order through the netlist
    std::unordered_map<std::string, size_t> by_in;  // "comp/in_pin" -> position in ids
    for (size_t j = 0; j < ids.size(); ++j) {
      const ScanFlop& f = s.flops[size_t(ids[j])].names;
      by_in[f.comp + "/" + f.in_pin] = j;
    }
    std::vector<int> seq;
    std::vector<char> seen(ids.size(), 0);
    std::string cur = ch.start_comp + "/" + ch.start_pin;
    while (true) {
      auto it = net_of.find(cur);
      if (it == net_of.end()) break;
      long next = -1;
      for (const DefConn& c : def.nets[size_t(it->second)].conns) {
        auto f = by_in.find(c.comp + "/" + c.pin);
        if (f != by_in.end() && !seen[f->second]) next = long(f->second);
      }
      if (next < 0) break;
      seen[size_t(next)] = 1;
      seq.push_back(int(next));
      const ScanFlop& f = s.flops[size_t(ids[size_t(next)])].names;
      cur = f.comp + "/" + f.out_pin;
    }
    bool traced = seq.size() == ids.size();
    if (traced) {  // the last flop must drive the stop
      auto it = net_of.find(cur);
      auto st = net_of.find(ch.stop_comp + "/" + ch.stop_pin);
      traced = it != net_of.end() && st != net_of.end() && it->second == st->second;
    }
    if (!traced) {
      seq.resize(ids.size());
      std::iota(seq.begin(), seq.end(), 0);
    }
    ChainOrder o;
    o.chain = int(k);
    for (size_t j = 0; j < seq.size(); ++j) {
      int g = group[size_t(seq[j])];
      if (g >= 0 && j > 0 && group[size_t(seq[j - 1])] == g) o.blocks.back().push_back(ids[size_t(seq[j])]);
      else o.blocks.push_back({ids[size_t(seq[j])]});
    }
    s.order.push_back(std::move(o));
  }
  return s;
}

void match_names(ScanDef& sd, const Def& def) {
  std::unordered_map<std::string, std::string> name;  // unescaped -> as in the DEF
  for (const DefComp& c : def.comps) name[def_unescape(c.name)] = c.name;
  auto fix = [&](std::string& s) {
    if (s == "PIN") return;
    auto it = name.find(def_unescape(s));
    if (it != name.end()) s = it->second;
  };
  for (ScanChain& c : sd.chains) {
    fix(c.start_comp);
    fix(c.stop_comp);
    for (ScanFlop& f : c.floating) fix(f.comp);
    for (auto& g : c.ordered)
      for (ScanFlop& f : g) fix(f.comp);
  }
}

ScanIgnore scan_ignore(const Def& def, ScanDef sd, const std::string& scan_enable_port) {
  match_names(sd, def);
  ScanIgnore r;
  for (const ScanChain& c : sd.chains) {
    for (const ScanFlop& f : c.floating) r.pins.push_back({f.comp, f.in_pin});
    for (const auto& g : c.ordered)
      for (const ScanFlop& f : g) r.pins.push_back({f.comp, f.in_pin});
  }
  if (!scan_enable_port.empty())
    for (const DefNet& n : def.nets)
      for (const DefConn& k : n.conns)
        if (k.comp == "PIN" && k.pin == scan_enable_port) r.nets.push_back(n.name);
  return r;
}

namespace {

// Open path through blocks from point s to point e (fixed ends). Cost of a hop
// is out(a) -> in(b), so reversing a stretch changes its inner hops; deltas
// are computed exactly.
struct Path {
  P s, e;
  std::vector<Blk> b;  // all blocks, by id
  std::vector<int> ord;

  double hop(int a, int c) const { return dist(b[size_t(a)].out, b[size_t(c)].in); }
  P out_of(long pos) const { return pos < 0 ? s : b[size_t(ord[size_t(pos)])].out; }
  P in_of(long pos) const { return pos >= long(ord.size()) ? e : b[size_t(ord[size_t(pos)])].in; }
  double length() const {
    double l = 0;
    for (long i = 0; i <= long(ord.size()); ++i) l += dist(out_of(i - 1), in_of(i));
    for (int x : ord) l += b[size_t(x)].inner;
    return l;
  }
  // nearest neighbour from s, cell-center distances
  void nearest() {
    std::vector<int> left = ord, res;
    P cur = s;
    while (!left.empty()) {
      size_t best = 0;
      double bd = std::numeric_limits<double>::max();
      for (size_t i = 0; i < left.size(); ++i) {
        double d = dist(cur, b[size_t(left[i])].in);
        if (d < bd) bd = d, best = i;
      }
      res.push_back(left[best]);
      cur = b[size_t(left[best])].out;
      left[best] = left.back();
      left.pop_back();
    }
    ord = res;
  }
  // 2-opt (reverse ord[i..j]) and or-opt (move a run of 1..3 blocks), until no gain
  void improve() {
    const long n = long(ord.size());
    if (n < 2) return;
    for (int pass = 0; pass < 100; ++pass) {
      bool any = false;
      for (long i = 0; i < n; ++i) {
        // inner hops of ord[i..j] forward and reversed, accumulated as j grows
        double fwd = 0, rev = 0;
        for (long j = i + 1; j < n; ++j) {
          fwd += hop(ord[size_t(j - 1)], ord[size_t(j)]);
          rev += hop(ord[size_t(j)], ord[size_t(j - 1)]);
          double before = dist(out_of(i - 1), in_of(i)) + fwd + dist(out_of(j), in_of(j + 1));
          double after = dist(out_of(i - 1), in_of(j)) + rev + dist(out_of(i), in_of(j + 1));
          if (after < before - 1e-6) {
            std::reverse(ord.begin() + i, ord.begin() + j + 1);
            any = true;
            fwd = rev = 0;
            for (long k = i + 1; k <= j; ++k) {
              fwd += hop(ord[size_t(k - 1)], ord[size_t(k)]);
              rev += hop(ord[size_t(k)], ord[size_t(k - 1)]);
            }
          }
        }
      }
      for (long len = 1; len <= 3; ++len) {
        for (long i = 0; i + len <= n; ++i) {
          // remove ord[i..i+len-1]
          double gain = dist(out_of(i - 1), in_of(i)) + dist(out_of(i + len - 1), in_of(i + len)) -
                        dist(out_of(i - 1), in_of(i + len));
          std::vector<int> run(ord.begin() + i, ord.begin() + i + len);
          std::vector<int> rest;
          rest.reserve(size_t(n - len));
          rest.insert(rest.end(), ord.begin(), ord.begin() + i);
          rest.insert(rest.end(), ord.begin() + i + len, ord.end());
          P rin = b[size_t(run.front())].in, rout = b[size_t(run.back())].out;
          long best = -1;
          double bestd = gain - 1e-6;
          for (long p = 0; p <= long(rest.size()); ++p) {  // insert before rest[p]
            P a = p == 0 ? s : b[size_t(rest[size_t(p - 1)])].out;
            P c = p == long(rest.size()) ? e : b[size_t(rest[size_t(p)])].in;
            double add = dist(a, rin) + dist(rout, c) - dist(a, c);
            if (add < bestd) bestd = add, best = p;
          }
          if (best >= 0 && best != i) {
            rest.insert(rest.begin() + best, run.begin(), run.end());
            ord = rest;
            any = true;
          }
        }
      }
      if (!any) break;
    }
  }
};

}  // namespace

ReorderResult reorder_scan(const Db& db, Scan& scan, ReorderOptions opt) {
  auto t0 = std::chrono::steady_clock::now();
  ReorderResult r;
  r.before = scan.total_length(db);
  const size_t K = scan.order.size();
  // every block gets a global id; per chain, the last block stays put
  std::vector<std::vector<int>> blocks;
  std::vector<Blk> geo;
  std::vector<int> owner;  // original chain of each block
  std::vector<std::vector<int>> mid(K);  // reorderable block ids per chain
  std::vector<int> last(K, -1);
  for (size_t k = 0; k < K; ++k) {
    const auto& bs = scan.order[k].blocks;
    for (size_t j = 0; j < bs.size(); ++j) {
      int id = int(blocks.size());
      blocks.push_back(bs[j]);
      geo.push_back(block(db, scan, bs[j]));
      owner.push_back(int(k));
      if (j + 1 == bs.size()) last[k] = id;
      else mid[k].push_back(id);
    }
  }
  auto start_p = [&](size_t k) { return end_point(db, scan.start[k]); };
  auto end_p = [&](size_t k) { return last[k] >= 0 ? geo[size_t(last[k])].in : end_point(db, scan.stop[k]); };

  // group chains by partition (chains without a partition stand alone)
  std::vector<std::vector<size_t>> parts;
  {
    std::unordered_map<std::string, size_t> pid;
    for (size_t k = 0; k < K; ++k) {
      const std::string& p = scan.def.chains[k].partition;
      if (!opt.across_chains || p.empty()) {
        parts.push_back({k});
        continue;
      }
      auto it = pid.find(p);
      if (it == pid.end()) pid[p] = parts.size(), parts.push_back({k});
      else parts[it->second].push_back(k);
    }
  }

  std::vector<std::vector<int>> assign(K);  // new reorderable blocks per chain
  for (const auto& part : parts) {
    if (part.size() == 1) {
      assign[part[0]] = mid[part[0]];
      continue;
    }
    // one tour through every reorderable block of the partition
    Path all;
    all.b = geo;
    for (size_t k : part) all.ord.insert(all.ord.end(), mid[k].begin(), mid[k].end());
    all.s = start_p(part[0]);
    all.e = all.s;
    all.nearest();
    all.improve();
    // cut into pieces of the chains' sizes, try several rotations of the tour,
    // and give each piece (in either direction) to the chain it fits best
    const size_t n = all.ord.size(), m = part.size();
    std::vector<size_t> size(m);
    for (size_t i = 0; i < m; ++i) size[i] = mid[part[i]].size();
    double best = std::numeric_limits<double>::max();
    std::vector<std::vector<int>> best_assign;
    const size_t steps = std::min<size_t>(n, 64);
    for (size_t st = 0; st < steps; ++st) {
      size_t off = n * st / steps;
      std::vector<std::vector<int>> piece(m);
      size_t pos = off;
      for (size_t i = 0; i < m; ++i)
        for (size_t c = 0; c < size[i]; ++c) piece[i].push_back(all.ord[(pos++) % n]);
      // cost[piece][chain], orientation chosen per pair
      std::vector<std::vector<double>> cost(m, std::vector<double>(m));
      std::vector<std::vector<char>> flip(m, std::vector<char>(m));
      for (size_t i = 0; i < m; ++i)
        for (size_t j = 0; j < m; ++j) {
          if (piece[i].size() != size[j]) {
            cost[i][j] = std::numeric_limits<double>::max() / 4;
            continue;
          }
          if (piece[i].empty()) {
            cost[i][j] = dist(start_p(part[j]), end_p(part[j]));
            continue;
          }
          const Blk &f = geo[size_t(piece[i].front())], &l = geo[size_t(piece[i].back())];
          double a = dist(start_p(part[j]), f.in) + dist(l.out, end_p(part[j]));
          double b = dist(start_p(part[j]), l.in) + dist(f.out, end_p(part[j]));
          cost[i][j] = std::min(a, b);
          flip[i][j] = b < a;
        }
      // best piece -> chain matching: exhaustive for few chains, greedy otherwise
      std::vector<size_t> perm(m);
      std::iota(perm.begin(), perm.end(), 0);
      std::vector<size_t> bp = perm;
      double bc = std::numeric_limits<double>::max();
      if (m <= 8) {
        do {
          double c = 0;
          for (size_t i = 0; i < m; ++i) c += cost[i][perm[i]];
          if (c < bc) bc = c, bp = perm;
        } while (std::next_permutation(perm.begin(), perm.end()));
      } else {
        std::vector<char> used(m, 0);
        bc = 0;
        for (size_t i = 0; i < m; ++i) {
          size_t bj = 0;
          double bv = std::numeric_limits<double>::max();
          for (size_t j = 0; j < m; ++j)
            if (!used[j] && cost[i][j] < bv) bv = cost[i][j], bj = j;
          used[bj] = 1, bp[i] = bj, bc += bv;
        }
      }
      if (bc < best) {
        best = bc;
        best_assign.assign(m, {});
        for (size_t i = 0; i < m; ++i) {
          std::vector<int> p = piece[i];
          if (flip[i][bp[i]]) std::reverse(p.begin(), p.end());
          best_assign[bp[i]] = p;
        }
      }
    }
    for (size_t j = 0; j < m; ++j) assign[part[j]] = best_assign[j];
  }

  // refine every chain as an open path from its start to its last block
  for (size_t k = 0; k < K; ++k) {
    Path p;
    p.b = geo;
    p.s = start_p(k);
    p.e = end_p(k);
    p.ord = assign[k];
    if (!opt.across_chains) p.nearest();
    p.improve();
    // keep the original order if the search did not beat it (only possible within one chain)
    if (!opt.across_chains) {
      Path o = p;
      o.ord = mid[k];
      if (o.length() <= p.length()) p.ord = mid[k];
    }
    ChainOrder& co = scan.order[k];
    co.blocks.clear();
    for (int id : p.ord) {
      co.blocks.push_back(blocks[size_t(id)]);
      if (owner[size_t(id)] != int(k)) ++r.moved_between_chains;
    }
    if (last[k] >= 0) co.blocks.push_back(blocks[size_t(last[k])]);
  }
  r.after = scan.total_length(db);
  r.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  return r;
}

std::string scandef_for_order(const Scan& scan) {
  ScanDef s = scan.def;
  for (size_t k = 0; k < s.chains.size(); ++k) {
    ScanChain& c = s.chains[k];
    c.floating.clear();
    c.ordered.clear();
    for (const auto& b : scan.order[k].blocks) {
      if (b.size() == 1) {
        c.floating.push_back(scan.flops[size_t(b[0])].names);
      } else {
        std::vector<ScanFlop> g;
        for (int f : b) g.push_back(scan.flops[size_t(f)].names);
        c.ordered.push_back(g);
      }
    }
  }
  return write_scandef(s);
}

std::string innovus_eco(const Def& def, const Scan& scan) {
  std::unordered_map<std::string, std::string> net_of;  // "comp/pin" -> net name
  for (const DefNet& n : def.nets)
    for (const DefConn& k : n.conns) net_of[k.comp + "/" + k.pin] = n.name;
  auto net = [&](const std::string& comp, const std::string& pin) {
    auto it = net_of.find(comp + "/" + pin);
    if (it == net_of.end()) throw std::runtime_error("scan eco: " + comp + "/" + pin + " is on no net");
    return def_unescape(it->second);
  };
  std::ostringstream o;
  o << "# Scan reorder ECO: reconnect each scan input to its new predecessor's scan output.\n";
  int changed = 0;
  for (size_t k = 0; k < scan.order.size(); ++k) {
    const ScanChain& ch = scan.def.chains[k];
    std::string pred_comp = ch.start_comp, pred_pin = ch.start_pin;
    for (const auto& b : scan.order[k].blocks) {
      const ScanFlop& f = scan.flops[size_t(b.front())].names;
      std::string want = net(pred_comp, pred_pin);
      if (net(f.comp, f.in_pin) != want) {
        std::string inst = def_unescape(f.comp);
        o << "disconnect_pin -inst {" << inst << "} -pin " << f.in_pin << "\n";
        o << "connect_pin -inst {" << inst << "} -pin " << f.in_pin << " -net {" << want << "}\n";
        ++changed;
      }
      const ScanFlop& l = scan.flops[size_t(b.back())].names;
      pred_comp = l.comp, pred_pin = l.out_pin;
    }
  }
  o << "# " << changed << " scan inputs reconnected\n";
  return o.str();
}

}  // namespace pl
