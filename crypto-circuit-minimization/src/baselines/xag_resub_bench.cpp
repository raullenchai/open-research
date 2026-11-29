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

static xag_network load_slp(const std::string& path, size_t& slp_and) {
  xag_network ntk;
  std::unordered_map<std::string, xag_network::signal> wires;
  std::vector<std::string> outputs;
  std::ifstream in(path);
  std::string line;
  bool in_slp = false;
  slp_and = 0;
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
      std::vector<std::string> ins; parse_range(line.substr(7), ins);
      for (auto& name : ins) wires[name] = ntk.create_pi();
      continue;
    }
    if (line.rfind("Outputs:", 0) == 0) { parse_range(line.substr(8), outputs); continue; }
    if (line == "begin SLP") { in_slp = true; continue; }
    if (line.rfind("end ", 0) == 0) { in_slp = false; continue; }
    if (!in_slp) continue;
    std::istringstream iss(line);
    std::string op, dst, a, b; iss >> op >> dst >> a;
    if (op == "NOT") wires[dst] = !wires.at(a);
    else if (op == "AND") { iss >> b; ++slp_and; wires[dst] = ntk.create_and(wires.at(a), wires.at(b)); }
    else if (op == "XOR") { iss >> b; wires[dst] = ntk.create_xor(wires.at(a), wires.at(b)); }
    else if (op == "XNOR") { iss >> b; wires[dst] = !ntk.create_xor(wires.at(a), wires.at(b)); }
  }
  for (auto& name : outputs) ntk.create_po(wires.at(name));
  return ntk;
}

struct Stats { uint32_t and_g, xor_g, and_d, gate_d; };
static Stats measure(const xag_network& ntk) {
  uint32_t a = 0, x = 0;
  ntk.foreach_gate([&](auto n) { if (ntk.is_and(n)) ++a; else if (ntk.is_xor(n)) ++x; });
  depth_view<xag_network, mc_cost<xag_network>> dv_mc(ntk);
  depth_view<xag_network> dv_g(ntk);
  return {a, x, dv_mc.depth(), dv_g.depth()};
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
  for (int batch = 0; batch < 16; ++batch) {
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

  std::ofstream jf("mockturtle_xag_resub_results.json");
  jf << "[\n";
  for (size_t idx = 0; idx < cases.size(); ++idx) {
    auto& c = cases[idx];
    size_t sa = 0;
    auto orig = load_slp(c.file, sa);
    auto st0 = measure(orig);
    std::cout << "=== " << c.name << " (SLP AND=" << sa << " | XAG init AND=" << st0.and_g << " XOR=" << st0.xor_g << " AD=" << st0.and_d << " GD=" << st0.gate_d << ") ===" << std::endl;

    auto t0 = std::chrono::steady_clock::now();
    xag_network cur = xag_constant_fanin_optimization(orig);
    cur = cleanup_dangling(cur);
    // Run xag_resubstitution!
    {
      depth_view<xag_network> dv(cur);
      fanout_view<depth_view<xag_network>> fv(dv);
      xag_resubstitution(fv, rps);
    }
    cur = cleanup_dangling(cur);
    auto st_resub1 = measure(cur);
    std::cout << "  after xag_resub r1: AND=" << st_resub1.and_g << " XOR=" << st_resub1.xor_g << " AD=" << st_resub1.and_d << " GD=" << st_resub1.gate_d << std::endl;

    // Follow with MC cut_rewriting + second xag_resub
    cut_rewriting_with_compatibility_graph(cur, resyn_mc, cps, nullptr, mc_cost<xag_network>());
    cur = cleanup_dangling(cur);
    {
      depth_view<xag_network> dv(cur);
      fanout_view<depth_view<xag_network>> fv(dv);
      xag_resubstitution(fv, rps);
    }
    cur = cleanup_dangling(cur);
    auto stf = measure(cur);
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    bool eq = sim_equiv(orig, cur);
    std::cout << "  FINAL xag_resub+mc: AND=" << stf.and_g << " XOR=" << stf.xor_g << " AD=" << stf.and_d << " GD=" << stf.gate_d << " eq1024=" << (eq?"true":"false") << " (" << secs << "s)" << std::endl;

    jf << "  {\"name\": \"" << c.name << "\", \"slp_and\": " << sa
       << ", \"xag_init\": {\"and\": " << st0.and_g << ", \"xor\": " << st0.xor_g << ", \"and_depth\": " << st0.and_d << ", \"gate_depth\": " << st0.gate_d << "}"
       << ", \"after_resub1\": {\"and\": " << st_resub1.and_g << ", \"xor\": " << st_resub1.xor_g << ", \"and_depth\": " << st_resub1.and_d << ", \"gate_depth\": " << st_resub1.gate_d << "}"
       << ", \"final\": {\"and\": " << stf.and_g << ", \"xor\": " << stf.xor_g << ", \"and_depth\": " << stf.and_d << ", \"gate_depth\": " << stf.gate_d << "}"
       << ", \"sim1024_equiv\": " << (eq?"true":"false") << ", \"seconds\": " << secs << "}"
       << (idx + 1 < cases.size() ? "," : "") << "\n";
  }
  jf << "]\n";
  std::cout << "DONE_XAG_RESUB" << std::endl;
  return 0;
}
