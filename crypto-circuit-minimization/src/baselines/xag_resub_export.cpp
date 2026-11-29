#include <chrono>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>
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

static xag_network load_slp(const std::string& path, std::vector<std::string>& in_names, std::vector<std::string>& out_names) {
  xag_network ntk;
  std::unordered_map<std::string, xag_network::signal> wires;
  std::ifstream in(path);
  std::string line;
  bool in_slp = false;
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
      parse_range(line.substr(7), in_names);
      for (auto& name : in_names) wires[name] = ntk.create_pi();
      continue;
    }
    if (line.rfind("Outputs:", 0) == 0) { parse_range(line.substr(8), out_names); continue; }
    if (line == "begin SLP") { in_slp = true; continue; }
    if (line.rfind("end ", 0) == 0) { in_slp = false; continue; }
    if (!in_slp) continue;
    std::istringstream iss(line);
    std::string op, dst, a, b; iss >> op >> dst >> a;
    if (op == "NOT") wires[dst] = !wires.at(a);
    else if (op == "AND") { iss >> b; wires[dst] = ntk.create_and(wires.at(a), wires.at(b)); }
    else if (op == "XOR") { iss >> b; wires[dst] = ntk.create_xor(wires.at(a), wires.at(b)); }
    else if (op == "XNOR") { iss >> b; wires[dst] = !ntk.create_xor(wires.at(a), wires.at(b)); }
  }
  for (auto& name : out_names) ntk.create_po(wires.at(name));
  return ntk;
}

static void export_slp(const xag_network& ntk, const std::vector<std::string>& in_names,
                       const std::vector<std::string>& out_names, const std::string& circ_name,
                       const std::string& out_path) {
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

  std::ofstream out(out_path);
  out << "begin circuit " << circ_name << "\n";
  out << "# Tally: " << c_and << " AND, " << c_xor << " XOR, " << c_xnor << " XNOR, " << c_not << " NOT, " << gates.size() << " Gates\n";
  out << "Inputs: " << (in_names.size()==768 ? "iv1:iv256 x1:x512" : "x1:x512") << "\n";
  out << "Outputs: y1:y256\n";
  out << "Internal:";
  for (auto& nm : internals) if (!renames.count(nm)) out << " " << nm;
  out << "\nGateSyntax: GateName Output Inputs\nbegin SLP\n";
  for (auto& g : gates) {
    if (g.op == "NOT") out << "NOT " << g.out << " " << g.a << "\n";
    else out << g.op << " " << g.out << " " << g.a << " " << g.b << "\n";
  }
  out << "end SLP\nend circuit\n";
  std::cout << "EXPORTED " << out_path << ": AND=" << c_and << " XOR=" << c_xor << " XNOR=" << c_xnor << " NOT=" << c_not << " Gates=" << gates.size() << std::endl;
}

int main() {
  resubstitution_params rps;
  rps.max_pis = 10;
  rps.max_inserts = 2;
  rps.max_divisors = 250;
  rps.progress = false;

  for (auto [name, file, outf] : std::vector<std::tuple<std::string,std::string,std::string>>{
    {"sha256-input512-v4-resub", "circuits/v4_fixed512_a21776.slp", "circuits/v4_fixed512_a21776_resub.slp"},
    {"sha256-iv256+input512-v4-resub", "circuits/v4_var768_a22246.slp", "circuits/v4_var768_a22246_resub.slp"},
  }) {
    std::vector<std::string> ins, outs;
    auto cur = load_slp(file, ins, outs);
    for (int r = 0; r < 3; ++r) {
      depth_view<xag_network> dv(cur);
      fanout_view<depth_view<xag_network>> fv(dv);
      xag_resubstitution(fv, rps);
      cur = cleanup_dangling(cur);
    }
    export_slp(cur, ins, outs, name, outf);
  }
  return 0;
}
