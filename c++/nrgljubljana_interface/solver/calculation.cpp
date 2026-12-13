#include "./calculation.hpp"
#include "../dmft/common.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <regex>
#include <string_view>
#include <stdexcept>

namespace nrgljubljana_interface {

  namespace {

    // An orbital label split into its name and its index: d[1] gives d and 1, d[] gives d and nothing
    struct orbital_label_t {
      std::string name, index;
    };

    orbital_label_t split_label(std::string const &orbital) {
      auto const open = orbital.find('[');
      if (open == std::string::npos or orbital.back() != ']') throw std::invalid_argument("the orbital " + orbital + " is not of the form x[] or x[i]");
      return {orbital.substr(0, open), orbital.substr(open + 1, orbital.size() - open - 2)};
    }

    // The orbital's operator for an action (CR, AN or a slot #1) and a spin (UP, DO or a slot #2): d[CR, 1, UP]
    std::string orbital_operator(std::string const &orbital, std::string const &action, std::string const &spin) {
      auto const [name, index] = split_label(orbital);
      return name + "[" + action + ", " + (index.empty() ? "" : index + ", ") + spin + "]";
    }

    std::vector<std::string> spins_of(models::spin_t s) {
      switch (s) {
        case models::spin_t::up: return {"UP"};
        case models::spin_t::down: return {"DO"};
        default: return {"UP", "DO"};
      }
    }

    std::string spin_suffix(models::spin_t s) {
      switch (s) {
        case models::spin_t::up: return "-u";
        case models::spin_t::down: return "-d";
        default: return "";
      }
    }

    std::string join(std::vector<std::string> const &items, std::string const &separator) {
      std::string result;
      for (auto const &item : items) result += (result.empty() ? "" : separator) + item;
      return result;
    }

    std::string real_number(double x) {
      if (x == 0) return "0";
      char buffer[64];
      auto const [end, ec] = std::to_chars(buffer, buffer + sizeof(buffer), x);
      if (ec != std::errc{}) throw std::runtime_error("cannot format a number");
      std::string s(buffer, end);
      if (auto const e = s.find('e'); e != std::string::npos) {
        auto exponent = s.substr(e + 1);
        if (exponent.front() == '+') exponent.erase(0, 1);
        s = s.substr(0, e) + "*^" + exponent;
      }
      return s;
    }

    std::string regex_escape(std::string const &s) {
      std::string result;
      for (char c : s) {
        if (std::string_view(".^$|()[]{}*+?\\").find(c) != std::string_view::npos) result += '\\';
        result += c;
      }
      return result;
    }

    std::string with_final_newline(std::string const &text) { return text.empty() or text.back() == '\n' ? text : text + "\n"; }

  } // namespace

  std::string without_comments(std::string const &text) {
    std::string result;
    int depth = 0;
    for (std::size_t k = 0; k < text.size(); ++k) {
      if (depth == 0 and text[k] == '"') {
        auto const end = text.find('"', k + 1);
        auto const stop = end == std::string::npos ? text.size() : end + 1;
        result += text.substr(k, stop - k);
        k = stop - 1;
      } else if (text.compare(k, 2, "(*") == 0) {
        if (depth++ == 0) result += ' ';
        ++k;
      } else if (depth > 0 and text.compare(k, 2, "*)") == 0) {
        --depth;
        ++k;
      } else if (depth == 0) {
        result += text[k];
      }
    }
    return result;
  }

  std::string terminated(std::string const &text) {
    auto const code = without_comments(text);
    auto const last = code.find_last_not_of(" \t\r\n");
    auto result     = with_final_newline(text);
    if (last != std::string::npos and code[last] != ';') result += ";\n";
    return result;
  }

  bool assigns(std::string const &text, std::string const &symbol) {
    std::regex const r("(^|[^A-Za-z0-9$])" + regex_escape(symbol) + "\\s*:?=([^=]|$)");
    return std::regex_search(without_comments(text), r);
  }

  bool names_symbol(std::string const &text, std::string const &symbol) {
    std::regex const r("(^|[^A-Za-z0-9$])" + regex_escape(symbol) + "([^A-Za-z0-9$]|$)");
    return std::regex_search(without_comments(text), r);
  }

  std::string wl_number(std::complex<double> x) {
    if (x.imag() == 0) return "(" + real_number(x.real()) + ")";
    auto const im = real_number(std::abs(x.imag())) + " I";
    if (x.real() == 0) return "(" + std::string(x.imag() < 0 ? "-" : "") + im + ")";
    return "(" + real_number(x.real()) + (x.imag() < 0 ? " - " : " + ") + im + ")";
  }

  std::string operator_suffix(std::string const &orbital) {
    auto const [name, index] = split_label(orbital);
    return name + index;
  }

  std::vector<std::string> defined_operators(std::string const &operators_text) {
    std::vector<std::string> result;
    std::regex const r(R"(mt[A-Za-z]*Op\s*\[\s*"([^"]+)\")");
    auto const code = without_comments(operators_text);
    for (auto it = std::sregex_iterator(code.begin(), code.end(), r); it != std::sregex_iterator(); ++it) {
      auto const name = (*it)[1].str();
      if (std::find(result.begin(), result.end(), name) == result.end()) result.push_back(name);
    }
    return result;
  }

  interface_operators_t interface_operators(models::block_structure_t const &blocks, std::vector<std::string> const &orbitals,
                                            std::string const &symtype) {
    interface_operators_t result;
    std::string &t        = result.text;
    auto const singlet    = [&](std::string const &name, std::string const &op, bool expectation_value) {
      t += "mtSingletOp[\"" + name + "\", " + op + "];\n";
      if (expectation_value) result.expectation_values.push_back(name);
    };
    std::string const hint = "Hint /. params";
    auto const doublet     = [&](std::string const &name, std::string const &op) { t += "mtDoubletOp[\"" + name + "\", " + op + "];\n"; };
    auto const self        = [&](std::string const &op) { return "Chop @ Expand @ komutator[" + hint + ", " + op + "]"; };
    bool const nambu       = symtype == "SPSU2" or symtype == "SPU1";
    for (auto const &o : orbitals) {
      auto const x = operator_suffix(o);
      if (symtype == "U1") {
        for (auto const &[s, spin] : {std::pair{"u", "UP"}, std::pair{"d", "DO"}}) {
          doublet("A_" + x + "_" + s, "creation[" + o + ", " + spin + "]");
          doublet("self_" + x + "_" + s, self(orbital_operator(o, "CR", spin)));
        }
      } else {
        doublet("A_" + x, o);
        doublet("self_" + x, "(" + self(orbital_operator(o, "#1", "#2")) + ")&" + (symtype == "ISO" ? ", nnop[" + o + "]" : ""));
      }
      if (nambu) {
        auto const hole = "(-1)^#2 " + orbital_operator(o, "1-#1", "1-#2");
        doublet("Ac_" + x, "(" + hole + ")&");
        doublet("selfc_" + x, "(" + self(hole) + ")&");
      }
      singlet("n_" + x, "number[" + o + "]", true);
      singlet("n_" + x + "^2", "pow[number[" + o + "], 2]", true);
      if (symtype == "QSZ" or symtype == "U1" or symtype == "SPU1") {
        singlet("SZ" + x, "spinz[" + o + "]", true);
        singlet("n_" + x + "_u", "number[" + o + ", UP]", true);
        singlet("n_" + x + "_d", "number[" + o + ", DO]", true);
      } else if (symtype == "QS" or symtype == "SPSU2") {
        t += "mtTripletOp[\"sigma_" + x + "\", " + o + "];\n";
      }
    }
    if (not orbitals.empty() and orbitals.front() == "d[]") singlet("hop0", "hop[f[0], d[]]", true);

    // A component's name in the Hartree singlets: its orbital, with its spin in U1 and c for a hole
    auto const tag = [&](models::component_t const &c) {
      auto const x = operator_suffix(orbitals.at(c.orbital));
      if (symtype == "U1") return x + (c.spin == models::spin_t::up ? "_u" : "_d");
      return x + (c.hole ? "c" : "");
    };
    // S = {[ψ_i, Hint], ψ_j†}, ψ = c for a particle and c† for a hole, averaged over the spins of a component of both
    auto const anticommutator = [&](models::component_t const &ci, models::component_t const &cj) {
      auto const oi = orbitals.at(ci.orbital), oj = orbitals.at(cj.orbital);
      auto const si = spins_of(ci.spin), sj = spins_of(cj.spin);
      std::vector<std::string> terms;
      for (std::size_t s = 0; s < si.size(); ++s)
        terms.push_back("antikomutator[komutator[" + orbital_operator(oi, ci.hole ? "CR" : "AN", si[s]) + ", " + hint + "], "
                        + orbital_operator(oj, cj.hole ? "AN" : "CR", sj.at(s)) + "]");
      return terms.size() == 1 ? terms.front() : "(" + join(terms, " + ") + ") / " + std::to_string(terms.size());
    };
    if (symtype != "ISO")
      for (auto const &b : blocks) {
        auto const n = long(b.components.size());
        for (long i = 0; i < n; ++i)
          for (long j = i; j < n; ++j) {
            auto const &ci = b.components[i];
            auto S         = anticommutator(ci, b.components[j]);
            if (symtype == "SPSU2") {
              // with the element its spin partner fixes, so that S is a spin singlet
              auto const p = models::spin_partner(i, j, n / 2);
              S = "(" + S + (p.sign < 0 ? " - " : " + ") + "conj[" + anticommutator(b.components[p.i], b.components[p.j]) + "]) / 2";
            }
            auto const base = "SigmaHartree_" + tag(ci) + (i == j ? "" : "_" + tag(b.components[j]));
            auto const spin = symtype == "QSZ" ? spin_suffix(ci.spin) : std::string{};
            if (i == j) {
              singlet(base + spin, "Expand[" + S + "]", false);
              result.hartree.push_back({{b.name, i, j}, base + spin, ""});
            } else {
              singlet(base + spin, "Expand[(" + S + " + conj[" + S + "]) / 2]", false);
              singlet(base + "_im" + spin, "Expand[(" + S + " - conj[" + S + "]) / (2 I)]", false);
              result.hartree.push_back({{b.name, i, j}, base + spin, base + "_im" + spin});
            }
          }
      }
    return result;
  }

  correlator_table_t model_correlator_table(models::block_structure_t const &blocks, std::vector<std::string> const &orbitals,
                                            std::string const &symtype, std::optional<std::string> const &operators_text) {
    correlator_table_t t;
    t.gf          = models::gf_struct(blocks);
    auto const io = interface_operators(blocks, orbitals, symtype);
    t.ops         = io.expectation_values;
    if (operators_text)
      for (auto const &name : defined_operators(*operators_text))
        if (std::find(t.ops.begin(), t.ops.end(), name) == t.ops.end()) t.ops.push_back(name);
    t.hartree = io.hartree;

    auto const entry = [](block_element_t const &e, std::string const &op1, std::string const &op2, std::string const &suffix,
                          std::string const &type, int sign = 1) {
      return correlator_entry_t{e, op1 + "-" + op2 + (suffix.empty() ? "" : "-" + suffix), op1, op2, suffix, type, sign};
    };
    // The doublet of a component: A_x or self_x; in U1 per spin, A_x_u; for a hole Ac_x or selfc_x
    auto const doublet = [&](models::component_t const &c, bool self) {
      auto const x = operator_suffix(orbitals.at(c.orbital));
      if (symtype == "U1") return (self ? "self_" : "A_") + x + (c.spin == models::spin_t::up ? "_u" : "_d");
      if (c.hole) return (self ? "selfc_" : "Ac_") + x;
      return (self ? "self_" : "A_") + x;
    };
    std::pair<bool, bool> const gf_ops[] = {{false, false}, {true, false}, {false, true}, {true, true}};
    for (auto const &b : blocks) {
      auto const n = long(b.components.size());
      for (long i = 0; i < n; ++i)
        for (long j = 0; j < n; ++j) {
          auto const &ci = b.components[i], &cj = b.components[j];
          std::string suffix;
          if (symtype == "QSZ") suffix = spin_suffix(ci.spin).substr(1);
          if (symtype == "SPU1") suffix = "u";
          int const sign = ci.hole != cj.hole ? -1 : 1;
          for (int k = 0; k < 4; ++k)
            t.correlators[gf_correlators[k]].push_back(
               entry({b.name, i, j}, doublet(ci, gf_ops[k].first), doublet(cj, gf_ops[k].second), suffix, "d", sign));
        }
    }
    auto const n = long(orbitals.size());
    for (long k = 0; k < n; ++k)
      for (long l = 0; l < n; ++l) {
        auto const xk = operator_suffix(orbitals[k]), xl = operator_suffix(orbitals[l]);
        t.correlators["chi_NN"].push_back(entry({"imp", k, l}, "n_" + xk, "n_" + xl, "", "s"));
        if (symtype == "QSZ" or symtype == "U1" or symtype == "SPU1")
          t.correlators["chi_SS"].push_back(entry({"imp", k, l}, "SZ" + xk, "SZ" + xl, "", "s"));
        else if (symtype == "QS" or symtype == "SPSU2")
          t.correlators["chi_SS"].push_back(entry({"imp", k, l}, "sigma_" + xk, "sigma_" + xl, "", "t"));
      }
    return t;
  }

  checked_h_loc_t checked_h_loc(h_loc_t const &h_loc, models::block_structure_t const &blocks, std::string const &symtype, double tolerance) {
    std::string const pre = "h_loc: ";
    if (not(std::isfinite(tolerance) and tolerance >= 0)) throw std::invalid_argument(pre + "symmetry_tolerance must be finite and >= 0");
    std::vector<std::string> names;
    for (auto const &b : blocks) names.push_back(b.name);
    for (auto const &[name, m] : h_loc)
      if (std::find(names.begin(), names.end(), name) == names.end())
        throw std::invalid_argument(pre + name + " is not a block (blocks: " + join(names, ", ") + ")");
    checked_h_loc_t result;
    for (auto const &b : blocks) {
      auto const n = long(b.components.size());
      auto &h      = result.h_loc[b.name];
      h            = nda::matrix<std::complex<double>>::zeros({n, n});
      auto const it = h_loc.find(b.name);
      if (it == h_loc.end()) continue;
      auto const &m = it->second;
      if (m.extent(0) != n or m.extent(1) != n)
        throw std::invalid_argument(pre + b.name + " is " + std::to_string(m.extent(0)) + "x" + std::to_string(m.extent(1)) + ", the block is "
                                    + std::to_string(n) + "x" + std::to_string(n));
      double largest = 0;
      for (long i = 0; i < n; ++i)
        for (long j = 0; j < n; ++j) largest = std::max(largest, std::abs(m(i, j)));
      for (long i = 0; i < n; ++i)
        for (long j = 0; j < n; ++j) {
          auto const d = std::abs(m(i, j) - std::conj(m(j, i)));
          if (d > tolerance * largest)
            throw std::invalid_argument(pre + b.name + " is not Hermitian: " + to_string(block_element_t{b.name, i, j}) + " and "
                                        + to_string(block_element_t{b.name, j, i}) + " differ by " + dmft::detail::number(d) + " from conjugates, "
                                        + dmft::detail::number(d / largest) + " of the largest element of " + b.name + " (symmetry_tolerance "
                                        + dmft::detail::number(tolerance) + ")");
          if (d > 0) result.deviation = std::max(result.deviation, d / largest);
          h(i, j) = (m(i, j) + std::conj(m(j, i))) / 2.0;
        }
      if (symtype == "ISO" and largest > 0)
        throw std::invalid_argument(pre + "symtype=ISO admits no one-body term (it breaks the isospin symmetry); " + b.name + " is nonzero");
      if (symtype == "SPSU2") {
        auto symmetric = h;
        for (long i = 0; i < n; ++i)
          for (long j = 0; j < n; ++j) {
            auto const p = models::spin_partner(i, j, n / 2);
            auto const d = std::abs(h(i, j) - p.sign * std::conj(h(p.i, p.j)));
            if (d > tolerance * largest)
              throw std::invalid_argument(pre + "symtype=SPSU2 is spin symmetric (no field, singlet pairing), so " + to_string(block_element_t{b.name, i, j})
                                          + " = " + (p.sign < 0 ? "-" : "") + "conj(" + to_string(block_element_t{b.name, p.i, p.j})
                                          + "), but they differ by " + dmft::detail::number(d) + ", " + dmft::detail::number(d / largest)
                                          + " of the largest element of " + b.name + " (symmetry_tolerance " + dmft::detail::number(tolerance) + ")");
            if (d > 0) result.deviation = std::max(result.deviation, d / largest);
            symmetric(i, j) = (h(i, j) + p.sign * std::conj(h(p.i, p.j))) / 2.0;
          }
        h = symmetric;
      }
    }
    return result;
  }

  std::string hloc_text(h_loc_t const &h_loc, models::block_structure_t const &blocks, std::vector<std::string> const &orbitals) {
    std::vector<std::string> terms;
    for (auto const &b : blocks) {
      auto const &h = h_loc.at(b.name);
      auto const n  = long(b.components.size());
      for (long i = 0; i < n; ++i)
        for (long j = i; j < n; ++j) {
          auto const e = h(i, j);
          if (e == 0.0) continue;
          auto const &ci = b.components[i];
          auto const &cj = b.components[j];
          auto const oi  = orbitals.at(ci.orbital);
          auto const oj  = orbitals.at(cj.orbital);
          auto const si = spins_of(ci.spin), sj = spins_of(cj.spin);
          if (ci.hole and cj.hole) {
            if (i == j)
              terms.push_back(wl_number(-e.real()) + " number[" + oi + ", " + si.front() + "]");
            else
              terms.push_back("withAdjoint[" + wl_number(-e) + ", hoppingElement[" + oj + ", " + oi + ", " + sj.front() + ", " + si.front() + "]]");
          } else if (cj.hole) {
            terms.push_back("withAdjoint[" + wl_number(e) + ", pairCreation[" + oi + ", " + oj + ", " + si.front() + ", " + sj.front() + "]]");
          } else if (ci.hole) {
            terms.push_back("withAdjoint[" + wl_number(std::conj(e)) + ", pairCreation[" + oj + ", " + oi + ", " + sj.front() + ", " + si.front() + "]]");
          } else if (i == j) {
            terms.push_back(wl_number(e.real()) + " number[" + oi + (si.size() == 1 ? ", " + si.front() : "") + "]");
          } else {
            for (std::size_t s = 0; s < si.size(); ++s)
              terms.push_back("withAdjoint[" + wl_number(e) + ", hoppingElement[" + oi + ", " + oj + ", " + si[s] + ", " + sj.at(s) + "]]");
          }
        }
    }
    return "Hloc = " + (terms.empty() ? std::string("0") : join(terms, "\n  + ")) + ";\n";
  }

  bool is_complex(h_loc_t const &h_loc) {
    for (auto const &[name, m] : h_loc)
      for (long i = 0; i < m.extent(0); ++i)
        for (long j = 0; j < m.extent(1); ++j)
          if (m(i, j).imag() != 0) return true;
    return false;
  }

  void check_model_files(models::model_files_t const &files, std::map<std::string, double> const &model_parameters) {
    if (assigns(files.model_text, "H"))
      throw std::invalid_argument("the model " + files.model_file
                                  + " assigns H; a model defines Hint and optionally Heps, and the interface assembles H = H0 + Heps + Hloc + Hint + Hc");
    for (auto const &[name, value] : model_parameters)
      if (not names_symbol(files.model_text, name) and not(files.operators_text and names_symbol(*files.operators_text, name)))
        throw std::invalid_argument("the model parameter " + name + " is not a parameter of the model " + files.model_file
                                    + " (one-body terms from outside the model are given with h_loc)");
  }

  std::string explain_seed_error(std::string const &message, models::model_files_t const &files,
                                 std::map<std::string, double> const &model_parameters) {
    std::regex const r(R"(Unresolved symbol ([A-Za-z$][A-Za-z0-9$]*))");
    std::smatch m;
    if (not std::regex_search(message, m, r)) return message;
    auto const symbol = m[1].str();
    bool const named  = names_symbol(files.model_text, symbol) or (files.operators_text and names_symbol(*files.operators_text, symbol));
    if (not named or model_parameters.contains(symbol)) return message;
    return "the model " + files.model_file + " uses the parameter " + symbol + ", which model_parameters does not give (" + message + ")";
  }

  calculation_files_t calculation_files(models::model_files_t const &files, models::block_structure_t const &blocks,
                                        std::vector<std::string> const &orbitals, std::string const &symtype, h_loc_t const &h_loc,
                                        std::string const &param) {
    calculation_files_t result;
    result.model = terminated(files.model_text);
    if (not assigns(files.model_text, "Heps")) result.model += "Heps = 0;\n";
    result.model += hloc_text(h_loc, blocks, orbitals);
    result.model += "H = H0 + Heps + Hloc + Hint + Hc;\n";
    if (files.operators_text) result.operators = terminated(*files.operators_text);
    result.operators += interface_operators(blocks, orbitals, symtype).text;
    result.param = param;
    return result;
  }

  void write_calculation(std::string const &directory, calculation_files_t const &files, nrg::wilson_chain_t const &chain) {
    namespace fs   = std::filesystem;
    auto const put = [&](std::string const &name, std::string const &text) {
      std::ofstream out(fs::path(directory) / name);
      if (not(out << text)) throw std::runtime_error("Cannot write " + (fs::path(directory) / name).string());
    };
    put("model.m", files.model);
    put("modeloperators.m", files.operators);
    put("param", files.param);
    nrg::write_chain_file(chain, (fs::path(directory) / "chain.dat").string());
  }

} // namespace nrgljubljana_interface
