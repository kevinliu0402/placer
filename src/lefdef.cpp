#include "lefdef.h"

#include <algorithm>
#include <cstdlib>
#include <sstream>
#include <stdexcept>

namespace pl {

namespace {

struct Tok {
  std::string s;
  size_t off;  // byte offset in the text
};

// Splits on whitespace; '#' starts a comment to end of line. A ';' glued to
// the end of a word becomes its own token.
std::vector<Tok> tokenize(const std::string& t) {
  std::vector<Tok> out;
  size_t i = 0, n = t.size();
  while (i < n) {
    char c = t[i];
    if (c == ' ' || c == '\t' || c == '\n' || c == '\r') {
      ++i;
      continue;
    }
    if (c == '#') {
      while (i < n && t[i] != '\n') ++i;
      continue;
    }
    size_t b = i;
    if (c == '"') {  // quoted string
      ++i;
      while (i < n && t[i] != '"') ++i;
      if (i < n) ++i;
      out.push_back({t.substr(b, i - b), b});
      continue;
    }
    while (i < n && !(t[i] == ' ' || t[i] == '\t' || t[i] == '\n' || t[i] == '\r')) ++i;
    std::string w = t.substr(b, i - b);
    if (w.size() > 1 && w.back() == ';' && w[w.size() - 2] != '\\') {
      out.push_back({w.substr(0, w.size() - 1), b});
      out.push_back({";", i - 1});
    } else {
      out.push_back({w, b});
    }
  }
  return out;
}

double num(const std::string& s, const std::string& file) {
  char* end = nullptr;
  double v = std::strtod(s.c_str(), &end);
  if (end == s.c_str() || *end != '\0') throw std::runtime_error(file + ": expected a number, got '" + s + "'");
  return v;
}

struct Cursor {
  const std::vector<Tok>& t;
  const std::string& file;
  size_t i = 0;
  bool done() const { return i >= t.size(); }
  const std::string& peek(size_t k = 0) const {
    static const std::string empty;
    return i + k < t.size() ? t[i + k].s : empty;
  }
  const std::string& next() {
    if (done()) throw std::runtime_error(file + ": unexpected end of file");
    return t[i++].s;
  }
  void expect(const std::string& w) {
    const std::string& got = next();
    if (got != w) throw std::runtime_error(file + ": expected '" + w + "', got '" + got + "'");
  }
  void skip_statement() {  // up to and including ';'
    while (!done() && next() != ";") {
    }
  }
  double number() { return num(next(), file); }
};

}  // namespace

int Macro::pin_index(const std::string& n) const {
  for (size_t k = 0; k < pins.size(); ++k)
    if (pins[k].name == n) return static_cast<int>(k);
  return -1;
}

// ------------------------------------------------------------------ LEF

namespace {

// Words of a quoted LEF property string, with ';' as its own word.
std::vector<std::string> property_words(const std::string& quoted) {
  std::string body = quoted;
  if (!body.empty() && body.front() == '"') body.erase(0, 1);
  if (!body.empty() && body.back() == '"') body.pop_back();
  std::vector<std::string> out;
  for (const Tok& t : tokenize(body)) out.push_back(t.s);
  return out;
}

}  // namespace

const LefLayer* Lef::layer(const std::string& n) const {
  for (const LefLayer& l : layers)
    if (l.name == n) return &l;
  return nullptr;
}

double Lef::edge_space(int a, int b) const {
  for (const EdgeSpacing& e : edge_spacing)
    if ((e.a == a && e.b == b) || (e.a == b && e.b == a)) return e.spacing;
  return 0;
}

void Lef::read_text(const std::string& text, const std::string& file) {
  std::vector<Tok> toks = tokenize(text);
  Cursor c{toks, file};
  auto skip_block = [&](const std::string& name) {  // up to and including "END name"
    while (!(c.peek() == "END" && c.peek(1) == name)) {
      if (c.done()) throw std::runtime_error(file + ": block " + name + " is not closed");
      c.next();
    }
    c.next();
    c.next();
  };
  while (!c.done()) {
    const std::string w = c.next();
    if (w == "PROPERTYDEFINITIONS") {
      while (!(c.peek() == "END" && c.peek(1) == "PROPERTYDEFINITIONS")) {
        if (c.done()) throw std::runtime_error(file + ": PROPERTYDEFINITIONS is not closed");
        const std::string x = c.next();
        if (x == "LEF58_CELLEDGESPACINGTABLE" && c.peek() == "STRING" && c.peek(1).size() > 1 &&
            c.peek(1)[0] == '"') {
          c.next();
          std::vector<std::string> v = property_words(c.next());
          for (size_t k = 0; k + 3 < v.size(); ++k)
            if (v[k] == "EDGETYPE") {
              EdgeSpacing e;
              e.a = int(num(v[k + 1], file));
              e.b = int(num(v[k + 2], file));
              e.spacing = num(v[k + 3], file);
              edge_spacing.push_back(e);
              k += 3;
            }
        }
      }
      c.next();
      c.next();
      continue;
    }
    if (w == "UNITS" || w == "SPACING") {
      skip_block(w);
      continue;
    }
    if (w == "VIA" || w == "VIARULE" || w == "SITE" || w == "NONDEFAULTRULE") {
      std::string name = c.next();
      skip_block(name);
      continue;
    }
    if (w == "LAYER") {
      LefLayer l;
      l.name = c.next();
      while (!(c.peek() == "END" && c.peek(1) == l.name)) {
        if (c.done()) throw std::runtime_error(file + ": LAYER " + l.name + " is not closed");
        const std::string x = c.next();
        if (x == "TYPE") {
          l.routing = c.next() == "ROUTING";
        } else if (x == "DIRECTION") {
          l.horizontal = c.next() == "HORIZONTAL";
        } else if (x == "PITCH" && l.pitch == 0) {
          l.pitch = c.number();
        } else if (x == "WIDTH" && l.width == 0 && c.peek(1) == ";") {
          l.width = c.number();
        }
      }
      c.next();
      c.next();
      layers.push_back(l);
      continue;
    }
    if (w != "MACRO") continue;
    Macro m;
    m.name = c.next();
    while (!(c.peek() == "END" && c.peek(1) == m.name)) {
      if (c.done()) throw std::runtime_error(file + ": MACRO " + m.name + " is not closed");
      const std::string& w = c.next();
      if (w == "CLASS") {
        m.cls.clear();
        while (c.peek() != ";") m.cls += (m.cls.empty() ? "" : " ") + c.next();
        c.next();
      } else if (w == "SIZE") {
        m.w = c.number();
        c.expect("BY");
        m.h = c.number();
        c.expect(";");
      } else if (w == "PROPERTY") {
        const std::string name = c.next();
        if ((name == "LEF58_EDGETYPE" || name == "LEF57_EDGETYPE") && c.peek().size() > 1 && c.peek()[0] == '"') {
          std::vector<std::string> v = property_words(c.next());
          for (size_t k = 0; k + 2 < v.size(); ++k)
            if (v[k] == "EDGETYPE") {
              int t = int(num(v[k + 2], file));
              if (v[k + 1] == "LEFT" || v[k + 1] == "BOTH") m.edge_left = t;
              if (v[k + 1] == "RIGHT" || v[k + 1] == "BOTH") m.edge_right = t;
            }
        }
        c.skip_statement();
      } else if (w == "PIN") {
        MacroPin p;
        p.name = c.next();
        bool power = false, have = false;
        int ports = 0;
        std::string layer;
        Rect bb;
        while (!(c.peek() == "END" && c.peek(1) == p.name)) {
          if (c.done()) throw std::runtime_error(file + ": PIN " + p.name + " is not closed");
          const std::string& x = c.next();
          if (x == "USE") {
            const std::string& u = c.next();
            power = u == "POWER" || u == "GROUND";
            p.clock = u == "CLOCK";
          } else if (x == "PORT") {
            ++ports;
          } else if (x == "LAYER" && ports == 1) {
            layer = c.next();
          } else if (x == "RECT" && ports == 1) {
            if (c.peek() == "MASK") {
              c.next();
              c.next();
            }
            double a = c.number(), b = c.number(), d = c.number(), e = c.number();
            Rect r{std::min(a, d), std::min(b, e), std::max(a, d), std::max(b, e)};
            p.xspans.push_back({r.xl, r.xh});
            p.shapes.push_back({layer, r});
            if (!have) {
              bb = r;
              have = true;
            } else {
              bb = {std::min(bb.xl, r.xl), std::min(bb.yl, r.yl), std::max(bb.xh, r.xh), std::max(bb.yh, r.yh)};
            }
          }
        }
        c.next();
        c.next();
        if (!power) {
          p.x = have ? (bb.xl + bb.xh) / 2 : 0;
          p.y = have ? (bb.yl + bb.yh) / 2 : 0;
          p.box = bb;
          m.pins.push_back(p);
        }
      } else if (w == "OBS") {
        std::string layer;
        while (c.peek() != "END") {
          const std::string x = c.next();
          if (x == "LAYER") {
            layer = c.next();
          } else if (x == "RECT") {
            if (c.peek() == "MASK") {
              c.next();
              c.next();
            }
            double a = c.number(), b = c.number(), d = c.number(), e = c.number();
            m.obs.push_back({layer, {std::min(a, d), std::min(b, e), std::max(a, d), std::max(b, e)}});
          }
        }
        c.next();
      }
    }
    c.next();
    c.next();
    macros[m.name] = std::move(m);
  }
}

// ------------------------------------------------------------------ DEF

std::string def_unescape(const std::string& s) {
  std::string r;
  r.reserve(s.size());
  for (size_t i = 0; i < s.size(); ++i) {
    if (s[i] == '\\' && i + 1 < s.size()) {
      r += s[++i];
    } else {
      r += s[i];
    }
  }
  return r;
}

bool glob_match(const std::string& pat, const std::string& s) {
  size_t p = 0, i = 0, star = std::string::npos, mark = 0;
  while (i < s.size()) {
    if (p < pat.size() && (pat[p] == '?' || pat[p] == s[i])) {
      ++p;
      ++i;
    } else if (p < pat.size() && pat[p] == '*') {
      star = p++;
      mark = i;
    } else if (star != std::string::npos) {
      p = star + 1;
      i = ++mark;
    } else {
      return false;
    }
  }
  while (p < pat.size() && pat[p] == '*') ++p;
  return p == pat.size();
}

namespace {

void read_point(Cursor& c, long& x, long& y) {
  c.expect("(");
  x = static_cast<long>(c.number());
  y = static_cast<long>(c.number());
  c.expect(")");
}

void skip_section(Cursor& c, const std::string& name) {
  while (!(c.peek() == "END" && c.peek(1) == name)) {
    if (c.done()) throw std::runtime_error(c.file + ": section " + name + " is not closed");
    c.next();
  }
  c.next();
  c.next();
}

}  // namespace

Def read_def(const std::string& text, const std::string& file) {
  Def d;
  d.text = text;
  std::vector<Tok> toks = tokenize(text);
  Cursor c{toks, file};
  while (!c.done()) {
    const std::string w = c.next();
    if (w == "END") {  // END DESIGN (sections consume their own END)
      if (!c.done()) c.next();
    } else if (w == "DESIGN") {
      d.design = c.next();
      c.expect(";");
    } else if (w == "UNITS") {
      c.expect("DISTANCE");
      c.expect("MICRONS");
      d.dbu = static_cast<long>(c.number());
      c.expect(";");
    } else if (w == "DIEAREA") {
      bool first = true;
      while (c.peek() == "(") {
        long x, y;
        read_point(c, x, y);
        if (first) {
          d.die = {double(x), double(y), double(x), double(y)};
          first = false;
        } else {
          d.die = {std::min(d.die.xl, double(x)), std::min(d.die.yl, double(y)), std::max(d.die.xh, double(x)),
                   std::max(d.die.yh, double(y))};
        }
      }
      c.expect(";");
    } else if (w == "ROW") {
      DefRow r;
      r.name = c.next();
      r.site = c.next();
      r.x = static_cast<long>(c.number());
      r.y = static_cast<long>(c.number());
      r.orient = c.next();
      r.nx = r.ny = 1;
      if (c.peek() == "DO") {
        c.next();
        r.nx = static_cast<long>(c.number());
        c.expect("BY");
        r.ny = static_cast<long>(c.number());
        if (c.peek() == "STEP") {
          c.next();
          r.sx = static_cast<long>(c.number());
          r.sy = static_cast<long>(c.number());
        }
      }
      c.skip_statement();
      d.rows.push_back(r);
    } else if (w == "PINS") {
      c.skip_statement();
      while (c.peek() == "-") {
        c.next();
        DefPin p;
        p.name = c.next();
        while (c.peek() != ";") {
          const std::string& x = c.next();
          if (x == "NET") {
            p.net = c.next();
          } else if (x == "DIRECTION") {
            p.dir = c.next();
          } else if ((x == "PLACED" || x == "FIXED" || x == "COVER") && !p.placed) {
            read_point(c, p.x, p.y);
            p.placed = true;
          }
        }
        c.next();
        d.pins.push_back(p);
      }
      c.expect("END");
      c.expect("PINS");
    } else if (w == "COMPONENTS") {
      d.comp_begin = toks[c.i - 1].off;
      c.skip_statement();
      while (c.peek() == "-") {
        c.next();
        DefComp m;
        m.name = c.next();
        m.macro = c.next();
        while (c.peek() != ";") {
          const std::string& x = c.next();
          if (x == "PLACED" || x == "FIXED" || x == "COVER") {
            m.status = x;
            read_point(c, m.x, m.y);
            m.orient = c.next();
          } else if (x == "REGION" && c.peek() != "(") {
            m.region = c.next();
          }
        }
        c.next();
        d.comps.push_back(m);
      }
      c.expect("END");
      const Tok& e = toks[c.i];
      c.expect("COMPONENTS");
      d.comp_end = e.off + e.s.size();
    } else if (w == "BLOCKAGES") {
      c.skip_statement();
      while (c.peek() == "-") {
        c.next();
        bool placement = c.peek() == "PLACEMENT", hard = true;
        std::string layer;
        if (c.peek() == "LAYER") {
          c.next();
          layer = c.next();
        }
        while (c.peek() != ";") {
          const std::string& x = c.next();
          if (x == "SOFT" || x == "PARTIAL") hard = false;
          if (x == "RECT" && ((placement && hard) || !layer.empty())) {
            long a, b, e, f;
            read_point(c, a, b);
            read_point(c, e, f);
            Rect r{double(std::min(a, e)), double(std::min(b, f)), double(std::max(a, e)), double(std::max(b, f))};
            if (placement)
              d.place_blockages.push_back(r);
            else
              d.route_blockages.push_back({layer, r});
          }
        }
        c.next();
      }
      c.expect("END");
      c.expect("BLOCKAGES");
    } else if (w == "NETS") {
      c.skip_statement();
      while (c.peek() == "-") {
        c.next();
        DefNet n;
        n.name = c.next();
        bool attrs = false;  // after the first '+' only attributes follow (routing has '(' too)
        while (c.peek() != ";") {
          const std::string& x = c.next();
          if (x == "+") {
            attrs = true;
            if (c.peek() == "USE") {
              c.next();
              n.use = c.next();
            }
          } else if (x == "(" && !attrs) {
            DefConn k;
            k.comp = c.next();
            k.pin = c.next();
            while (c.next() != ")") {  // "+ SYNTHESIZED" inside a connection
            }
            n.conns.push_back(k);
          }
        }
        c.next();
        d.nets.push_back(std::move(n));
      }
      c.expect("END");
      c.expect("NETS");
    } else if (w == "SPECIALNETS") {
      c.skip_statement();
      while (c.peek() == "-") {
        c.next();
        std::string net = c.next();
        while (c.peek() != ";") {
          const std::string x = c.next();
          if (x != "ROUTED" && x != "NEW" && x != "FIXED" && x != "COVER" && x != "SHIELD") continue;
          if (x == "SHIELD") c.next();  // shield net name
          SpecialWire sw;
          sw.net = net;
          // "ROUTED + RECT layer ( x y ) ( x y )" (DEF 5.8, written by Innovus),
          // possibly after "+ SHAPE s" / "+ MASK n"; POLYGON is kept as its box
          bool shape_done = false;
          while (c.peek() == "+") {
            c.next();
            const std::string k = c.next();
            if (k == "RECT" || k == "POLYGON") {
              sw.layer = c.next();
              double xl = 1e300, yl = 1e300, xh = -1e300, yh = -1e300, px = 0, py = 0;
              while (c.peek() == "(") {
                c.next();
                std::string a = c.next(), b = c.next();
                double x1 = a == "*" ? px : num(a, file), y1 = b == "*" ? py : num(b, file);
                while (c.peek() != ")") c.next();
                c.next();
                xl = std::min(xl, x1), yl = std::min(yl, y1), xh = std::max(xh, x1), yh = std::max(yh, y1);
                px = x1, py = y1;
              }
              if (xh >= xl && yh >= yl) {
                sw.r = {xl, yl, xh, yh};
                d.special_wires.push_back(sw);
              }
              shape_done = true;
              break;
            }
            if (c.peek() != "(" && c.peek() != ";" && c.peek() != "+" && c.peek() != "NEW") c.next();
          }
          if (shape_done) continue;
          sw.layer = c.next();
          double width = c.number();
          while (c.peek() == "+") {  // + SHAPE STRIPE, + MASK n, + STYLE n
            c.next();
            c.next();
            if (c.peek() != "(" && c.peek() != ";" && c.peek() != "+" && c.peek() != "NEW") c.next();
          }
          std::vector<std::pair<double, double>> pts;
          double px = 0, py = 0;
          while (c.peek() == "(") {
            c.next();
            std::string a = c.next(), b = c.next();
            double x1 = a == "*" ? px : num(a, file), y1 = b == "*" ? py : num(b, file);
            while (c.peek() != ")") c.next();  // optional extension value
            c.next();
            pts.push_back({x1, y1});
            px = x1;
            py = y1;
          }
          if (pts.size() >= 2) {
            for (size_t k = 1; k < pts.size(); ++k) {
              double hw = width / 2;
              sw.r = {std::min(pts[k - 1].first, pts[k].first) - hw, std::min(pts[k - 1].second, pts[k].second) - hw,
                      std::max(pts[k - 1].first, pts[k].first) + hw, std::max(pts[k - 1].second, pts[k].second) + hw};
              d.special_wires.push_back(sw);
            }
          }
        }
        c.next();
      }
      c.expect("END");
      c.expect("SPECIALNETS");
    } else if (w == "REGIONS") {
      c.skip_statement();
      while (c.peek() == "-") {
        c.next();
        DefRegion r;
        r.name = c.next();
        while (c.peek() == "(") {
          long a, b, e, f;
          read_point(c, a, b);
          read_point(c, e, f);
          r.rects.push_back(
              {double(std::min(a, e)), double(std::min(b, f)), double(std::max(a, e)), double(std::max(b, f))});
        }
        while (c.peek() != ";") {
          const std::string& x = c.next();
          if (x == "TYPE") r.type = c.next();
        }
        c.next();
        d.regions.push_back(std::move(r));
      }
      c.expect("END");
      c.expect("REGIONS");
    } else if (w == "GROUPS") {
      c.skip_statement();
      while (c.peek() == "-") {
        c.next();
        DefGroup g;
        g.name = c.next();
        while (c.peek() != ";" && c.peek() != "+") g.patterns.push_back(c.next());
        while (c.peek() != ";") {
          const std::string& x = c.next();
          if (x == "REGION") g.region = c.next();
        }
        c.next();
        d.groups.push_back(std::move(g));
      }
      c.expect("END");
      c.expect("GROUPS");
    } else if (w == "VIAS" || w == "FILLS" ||
               w == "NONDEFAULTRULES" || w == "STYLES" || w == "SCANCHAINS" || w == "PROPERTYDEFINITIONS") {
      skip_section(c, w);
    }
  }
  if (d.comp_end == 0) throw std::runtime_error(file + ": no COMPONENTS section");
  return d;
}

std::string write_def(const Def& d, const std::vector<DefComp>& comps) {
  std::ostringstream o;
  o << d.text.substr(0, d.comp_begin);
  o << "COMPONENTS " << comps.size() << " ;\n";
  for (const DefComp& m : comps) {
    o << "- " << m.name << " " << m.macro;
    if (!m.status.empty()) o << " + " << m.status << " ( " << m.x << " " << m.y << " ) " << m.orient;
    o << " ;\n";
  }
  o << "END COMPONENTS";
  o << d.text.substr(d.comp_end);
  return o.str();
}

}  // namespace pl
