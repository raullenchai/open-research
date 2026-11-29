#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include <mockturtle/networks/xag.hpp>
#include <mockturtle/views/depth_view.hpp>
#include <mockturtle/views/fanout_view.hpp>
#include <mockturtle/views/topo_view.hpp>
#include <mockturtle/algorithms/cleanup.hpp>
#include <mockturtle/algorithms/cut_rewriting.hpp>
#include <mockturtle/algorithms/node_resynthesis/xag_npn.hpp>
#include <mockturtle/algorithms/xag_optimization.hpp>
#include <mockturtle/algorithms/xag_resub.hpp>

using namespace mockturtle;

struct SlpInterface {
  std::vector<std::string> inputs, outputs;
  std::string inputs_header, outputs_header;
};

static xag_network load_slp(const std::string& path, size_t& slp_and, size_t& slp_gates,
                            SlpInterface& interface) {
  xag_network ntk;
  std::unordered_map<std::string, xag_network::signal> wires;
  std::ifstream in(path);
  if (!in) throw std::runtime_error("Cannot open input SLP: " + path);
  std::string line;
  bool in_slp = false;
  slp_and = 0; slp_gates = 0;
  auto parse_range = [](const std::string& rest, std::vector<std::string>& out) {
    std::istringstream iss(rest);
    std::string tok;
    while (iss >> tok) {
      auto pos = tok.find(':');
      if (pos != std::string::npos) {
        std::string a = tok.substr(0, pos), b = tok.substr(pos + 1);
        size_t i = 0; while (i < a.size() && !std::isdigit(a[i])) ++i;
        std::string pref = a.substr(0, i);
        int lo = std::stoi(a.substr(i)), hi = std::stoi(b.substr(i));
        for (int k = lo; k <= hi; ++k) out.push_back(pref + std::to_string(k));
      } else out.push_back(tok);
    }
  };
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    if (line.rfind("Inputs:", 0) == 0) {
      interface.inputs_header = line;
      parse_range(line.substr(7), interface.inputs);
      for (auto& name : interface.inputs) wires[name] = ntk.create_pi();
      continue;
    }
    if (line.rfind("Outputs:", 0) == 0) {
      interface.outputs_header = line;
      parse_range(line.substr(8), interface.outputs);
      continue;
    }
    if (line == "begin SLP") { in_slp = true; continue; }
    if (line.rfind("end ", 0) == 0) { in_slp = false; continue; }
    if (!in_slp) continue;
    std::istringstream iss(line);
    std::string op, dst, a, b; iss >> op >> dst >> a;
    if (op == "NOT") { ++slp_gates; wires[dst] = !wires.at(a); }
    else if (op == "AND") { iss >> b; ++slp_and; ++slp_gates; wires[dst] = ntk.create_and(wires.at(a), wires.at(b)); }
    else if (op == "XOR") { iss >> b; ++slp_gates; wires[dst] = ntk.create_xor(wires.at(a), wires.at(b)); }
    else if (op == "XNOR") { iss >> b; ++slp_gates; wires[dst] = !ntk.create_xor(wires.at(a), wires.at(b)); }
  }
  for (auto& name : interface.outputs) ntk.create_po(wires.at(name));
  return ntk;
}

struct ExportStats { size_t and_g, xor_g, xnor_g, not_g, total_gates; };

static ExportStats export_slp(const xag_network& ntk, const SlpInterface& interface,
                              const std::string& circ_name, const std::string& out_path) {
  const auto& in_names = interface.inputs;
  const auto& out_names = interface.outputs;
  if (in_names.empty() || in_names.size() != ntk.num_pis() || out_names.size() != ntk.num_pos())
    throw std::runtime_error("SLP interface does not match network: " + out_path);
  topo_view<xag_network> tv(ntk);
  // Exact minimum-NOT polarity assignment on fixed XAG (XOR/XNOR absorb either phase)
  std::vector<uint8_t> need_pos(ntk.size(), 0), need_neg(ntk.size(), 0);
  tv.foreach_gate([&](auto n) {
    if (ntk.is_and(n)) {
      ntk.foreach_fanin(n, [&](auto f) {
        auto idx = ntk.node_to_index(ntk.get_node(f));
        if (ntk.is_complemented(f)) need_neg[idx] = 1; else need_pos[idx] = 1;
      });
    }
  });
  ntk.foreach_po([&](auto f) {
    auto idx = ntk.node_to_index(ntk.get_node(f));
    if (ntk.is_complemented(f)) need_neg[idx] = 1; else need_pos[idx] = 1;
  });
  std::vector<uint8_t> phase(ntk.size(), 0);
  tv.foreach_gate([&](auto n) {
    auto idx = ntk.node_to_index(n);
    if (ntk.is_xor(n) && need_neg[idx] && !need_pos[idx]) phase[idx] = 1;
  });

  std::vector<std::string> wname(ntk.size()), invname(ntk.size());
  size_t pi_idx = 0;
  ntk.foreach_pi([&](auto n) { wname[ntk.node_to_index(n)] = in_names[pi_idx++]; });

  struct Gate { std::string op, out, a, b; };
  std::vector<Gate> gates;
  std::vector<std::string> internals;
  auto emit = [&](const std::string& op, const std::string& a, const std::string& b = "", const std::string& forced = "") {
    std::string nm = forced.empty() ? ("t" + std::to_string(internals.size() + 1)) : forced;
    if (forced.empty()) internals.push_back(nm);
    gates.push_back({op, nm, a, b});
    return nm;
  };
  auto get_lit = [&](xag_network::signal f) -> std::string {
    auto n = ntk.get_node(f);
    auto idx = ntk.node_to_index(n);
    bool inv = ntk.is_complemented(f);
    if (idx == 0) {
      if (wname[0].empty()) wname[0] = emit("XOR", in_names[0], in_names[0]);
      if (!inv) return wname[0];
      if (invname[0].empty()) invname[0] = emit("NOT", wname[0]);
      return invname[0];
    }
    if (inv == (phase[idx] != 0)) return wname[idx];
    if (invname[idx].empty()) invname[idx] = emit("NOT", wname[idx]);
    return invname[idx];
  };

  tv.foreach_gate([&](auto n) {
    auto idx = ntk.node_to_index(n);
    xag_network::signal fs[2]; int k = 0;
    ntk.foreach_fanin(n, [&](auto f) { fs[k++] = f; });
    if (ntk.is_xor(n)) {
      auto i0 = ntk.node_to_index(ntk.get_node(fs[0]));
      auto i1 = ntk.node_to_index(ntk.get_node(fs[1]));
      bool inv = (ntk.is_complemented(fs[0]) ^ ntk.is_complemented(fs[1]) ^ (phase[i0]!=0) ^ (phase[i1]!=0) ^ (phase[idx]!=0));
      std::string a = (i0 == 0) ? get_lit(ntk.get_constant(false)) : wname[i0];
      std::string b = (i1 == 0) ? get_lit(ntk.get_constant(false)) : wname[i1];
      wname[idx] = emit(inv ? "XNOR" : "XOR", a, b);
    } else {
      wname[idx] = emit("AND", get_lit(fs[0]), get_lit(fs[1]));
    }
  });

  std::unordered_map<std::string, std::string> renames;
  std::unordered_map<std::string, bool> is_int;
  for (auto& nm : internals) is_int[nm] = true;
  size_t po_idx = 0;
  ntk.foreach_po([&](auto f) {
    std::string src = get_lit(f);
    std::string y = out_names[po_idx++];
    if (is_int.count(src) && !renames.count(src)) {
      renames[src] = y;
    } else {
      std::string z0 = get_lit(ntk.get_constant(false));
      emit("XOR", src, z0, y);
    }
  });

  size_t c_and = 0, c_xor = 0, c_xnor = 0, c_not = 0;
  for (auto& g : gates) {
    if (renames.count(g.out)) g.out = renames[g.out];
    if (renames.count(g.a)) g.a = renames[g.a];
    if (!g.b.empty() && renames.count(g.b)) g.b = renames[g.b];
    if (g.op == "AND") ++c_and;
    else if (g.op == "XOR") ++c_xor;
    else if (g.op == "XNOR") ++c_xnor;
    else if (g.op == "NOT") ++c_not;
  }

  std::ofstream out;
  out.exceptions(std::ios::failbit | std::ios::badbit);
  out.open(out_path);
  out << "begin circuit " << circ_name << "\n";
  out << "# Tally: " << c_and << " AND, " << c_xor << " XOR, " << c_xnor << " XNOR, " << c_not << " NOT, " << gates.size() << " Gates\n";
  out << interface.inputs_header << "\n";
  out << interface.outputs_header << "\n";
  out << "Internal:";
  for (auto& nm : internals) if (!renames.count(nm)) out << " " << nm;
  out << "\nGateSyntax: GateName Output Inputs\nbegin SLP\n";
  for (auto& g : gates) {
    if (g.op == "NOT") out << "NOT " << g.out << " " << g.a << "\n";
    else out << g.op << " " << g.out << " " << g.a << " " << g.b << "\n";
  }
  out << "end SLP\nend circuit\n";
  out.close();
  std::cout << "EXPORTED " << out_path << ": AND=" << c_and << " XOR=" << c_xor << " XNOR=" << c_xnor << " NOT=" << c_not << " Gates=" << gates.size() << std::endl;
  return {c_and, c_xor, c_xnor, c_not, gates.size()};
}

struct Stats { uint32_t and_g, xor_g, nodes, and_d, gate_d; };
static Stats measure(const xag_network& ntk) {
  uint32_t a = 0, x = 0;
  ntk.foreach_gate([&](auto n) { if (ntk.is_and(n)) ++a; else if (ntk.is_xor(n)) ++x; });
  depth_view<xag_network, mc_cost<xag_network>> dv_mc(ntk);
  depth_view<xag_network> dv_g(ntk);
  return {a, x, a + x, dv_mc.depth(), dv_g.depth()};
}

static std::vector<uint64_t> eval64(const xag_network& ntk, const std::vector<uint64_t>& pi_vals) {
  topo_view<xag_network> tv(ntk);
  std::vector<uint64_t> vals(ntk.size(), 0ULL);
  size_t pi_idx = 0;
  tv.foreach_pi([&](auto n) { vals[ntk.node_to_index(n)] = pi_vals[pi_idx++]; });
  tv.foreach_gate([&](auto n) {
    uint64_t cs[2]; int k = 0;
    ntk.foreach_fanin(n, [&](auto f) {
      uint64_t v = vals[ntk.node_to_index(ntk.get_node(f))];
      cs[k++] = ntk.is_complemented(f) ? ~v : v;
    });
    vals[ntk.node_to_index(n)] = ntk.is_and(n) ? (cs[0] & cs[1]) : (cs[0] ^ cs[1]);
  });
  std::vector<uint64_t> outs; outs.reserve(ntk.num_pos());
  ntk.foreach_po([&](auto f) {
    uint64_t v = vals[ntk.node_to_index(ntk.get_node(f))];
    outs.push_back(ntk.is_complemented(f) ? ~v : v);
  });
  return outs;
}

static bool sim_equiv(const xag_network& a, const xag_network& b) {
  std::mt19937_64 rng(0x20261127ULL);
  for (int batch = 0; batch < 64; ++batch) {
    std::vector<uint64_t> pats(a.num_pis());
    for (auto& v : pats) v = rng();
    if (eval64(a, pats) != eval64(b, pats)) return false;
  }
  return true;
}

int main() {
  struct Case { std::string name, file; };
  std::vector<Case> cases = {
    {"nist_fixed512", "circuits/nist_fixed512.slp"},
    {"v4_fixed512_a21776", "circuits/v4_fixed512_a21776.slp"},
    {"nist_var768", "circuits/nist_var768.slp"},
    {"v4_var768_a22246", "circuits/v4_var768_a22246.slp"},
  };
  xag_npn_resynthesis<xag_network, xag_network, xag_npn_db_kind::xag_complete> resyn_mc;
  cut_rewriting_params cps; cps.cut_enumeration_ps.cut_size = 4;
  resubstitution_params rps;
  rps.max_pis = 8;
  rps.max_inserts = 2;
  rps.max_divisors = 150;
  rps.progress = false;

  std::filesystem::create_directories("converged_out");
  std::ofstream jf;
  jf.exceptions(std::ios::failbit | std::ios::badbit);
  jf.open("mockturtle_xag_resub_converged.json");
  jf << "[\n";
  for (size_t idx = 0; idx < cases.size(); ++idx) {
    auto& c = cases[idx];
    size_t sa = 0, sg = 0;
    SlpInterface interface;
    auto orig = load_slp(c.file, sa, sg, interface);
    auto st0 = measure(orig);
    std::cout << "=== " << c.name << " (SLP AND=" << sa << " G=" << sg << " | XAG init AND=" << st0.and_g << " XOR=" << st0.xor_g << " nodes=" << st0.nodes << " AD=" << st0.and_d << " GD=" << st0.gate_d << ") ===" << std::endl;

    auto t0 = std::chrono::steady_clock::now();
    xag_network cur = xag_constant_fanin_optimization(orig);
    cur = cleanup_dangling(cur);
    int rounds = 0;
    Stats prev = measure(cur);
    for (int r = 1; r <= 10; ++r) {
      {
        depth_view<xag_network> dv(cur);
        fanout_view<depth_view<xag_network>> fv(dv);
        xag_resubstitution(fv, rps);
      }
      cur = cleanup_dangling(cur);
      cut_rewriting_with_compatibility_graph(cur, resyn_mc, cps, nullptr, mc_cost<xag_network>());
      cur = cleanup_dangling(cur);
      cur = xag_constant_fanin_optimization(cur);
      cur = cleanup_dangling(cur);
      Stats now = measure(cur);
      rounds = r;
      std::cout << "  round " << r << ": AND=" << now.and_g << " XOR=" << now.xor_g << " nodes=" << now.nodes << " AD=" << now.and_d << " GD=" << now.gate_d << std::endl;
      if (now.and_g == prev.and_g && now.xor_g == prev.xor_g && now.and_d == prev.and_d && now.gate_d == prev.gate_d) break;
      prev = now;
    }
    auto stf = measure(cur);
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    bool eq = sim_equiv(orig, cur);
    std::cout << "  CONVERGED (" << rounds << " rounds): AND=" << stf.and_g << " XOR=" << stf.xor_g << " nodes=" << stf.nodes << " AD=" << stf.and_d << " GD=" << stf.gate_d << " eq4096=" << (eq?"true":"false") << " (" << secs << "s)" << std::endl;

    const std::string export_path = "converged_out/" + c.name + "_converged.slp";
    const auto exported = export_slp(cur, interface, c.name + "_converged", export_path);

    jf << "  {\"name\": \"" << c.name << "\", \"slp_and\": " << sa << ", \"slp_gates\": " << sg
       << ", \"xag_init\": {\"and\": " << st0.and_g << ", \"xor\": " << st0.xor_g << ", \"nodes\": " << st0.nodes << ", \"and_depth\": " << st0.and_d << ", \"gate_depth\": " << st0.gate_d << "}"
       << ", \"rounds_to_convergence\": " << rounds
       << ", \"final\": {\"and\": " << stf.and_g << ", \"xor\": " << stf.xor_g << ", \"nodes\": " << stf.nodes << ", \"and_depth\": " << stf.and_d << ", \"gate_depth\": " << stf.gate_d << "}"
       << ", \"export_path\": \"" << export_path << "\""
       << ", \"exported\": {\"and\": " << exported.and_g << ", \"xor\": " << exported.xor_g
       << ", \"xnor\": " << exported.xnor_g << ", \"not\": " << exported.not_g << ", \"total_gates\": " << exported.total_gates << "}"
       << ", \"sim4096_equiv\": " << (eq?"true":"false") << ", \"seed\": \"0x20261127\", \"seconds\": " << secs << "}"
       << (idx + 1 < cases.size() ? "," : "") << "\n";
  }
  jf << "]\n";
  jf.close();
  std::cout << "DONE_CONVERGED" << std::endl;
  return 0;
}
