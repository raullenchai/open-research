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
#include <mockturtle/algorithms/cleanup.hpp>
#include <mockturtle/algorithms/cut_rewriting.hpp>
#include <mockturtle/algorithms/node_resynthesis/xag_npn.hpp>
#include <mockturtle/algorithms/xag_optimization.hpp>
#include <mockturtle/views/topo_view.hpp>

using namespace mockturtle;

static xag_network load_slp(const std::string& path, size_t& n_in, size_t& n_out, size_t& slp_and, size_t& slp_xor, size_t& slp_xnor, size_t& slp_not) {
  xag_network ntk;
  std::unordered_map<std::string, xag_network::signal> wires;
  std::vector<std::string> outputs;
  std::ifstream in(path);
  std::string line;
  bool in_slp = false;
  slp_and = slp_xor = slp_xnor = slp_not = 0;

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
      } else {
        out.push_back(tok);
      }
    }
  };

  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    if (line.rfind("Inputs:", 0) == 0) {
      std::vector<std::string> ins;
      parse_range(line.substr(7), ins);
      for (auto& name : ins) wires[name] = ntk.create_pi();
      n_in = ins.size();
      continue;
    }
    if (line.rfind("Outputs:", 0) == 0) {
      parse_range(line.substr(8), outputs);
      n_out = outputs.size();
      continue;
    }
    if (line == "begin SLP") { in_slp = true; continue; }
    if (line.rfind("end ", 0) == 0) { in_slp = false; continue; }
    if (!in_slp) continue;

    std::istringstream iss(line);
    std::string op, dst, a, b;
    iss >> op >> dst >> a;
    if (op == "NOT") {
      ++slp_not;
      wires[dst] = !wires.at(a);
    } else if (op == "AND") {
      iss >> b; ++slp_and;
      wires[dst] = ntk.create_and(wires.at(a), wires.at(b));
    } else if (op == "XOR") {
      iss >> b; ++slp_xor;
      wires[dst] = ntk.create_xor(wires.at(a), wires.at(b));
    } else if (op == "XNOR") {
      iss >> b; ++slp_xnor;
      wires[dst] = !ntk.create_xor(wires.at(a), wires.at(b));
    }
  }
  for (auto& name : outputs) ntk.create_po(wires.at(name));
  return ntk;
}

struct Stats {
  uint32_t and_g, xor_g, total_g, and_d, gate_d;
};

static Stats measure(const xag_network& ntk) {
  uint32_t a = 0, x = 0;
  ntk.foreach_gate([&](auto n) {
    if (ntk.is_and(n)) ++a;
    else if (ntk.is_xor(n)) ++x;
  });
  depth_view<xag_network, mc_cost<xag_network>> dv_mc(ntk);
  depth_view<xag_network> dv_g(ntk);
  return {a, x, a + x, dv_mc.depth(), dv_g.depth()};
}

static std::vector<uint64_t> eval64(const xag_network& ntk, const std::vector<uint64_t>& pi_vals) {
  topo_view<xag_network> tv(ntk);
  std::vector<uint64_t> vals(ntk.size(), 0ULL);
  vals[0] = 0ULL;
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
  std::vector<uint64_t> outs;
  outs.reserve(ntk.num_pos());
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
    {"v3_fixed512_a21899", "circuits/v3_fixed512_a21899.slp"},
    {"nist_var768", "circuits/nist_var768.slp"},
    {"v3_var768_a22270", "circuits/v3_var768_a22270.slp"},
  };

  xag_npn_resynthesis<xag_network, xag_network, xag_npn_db_kind::xag_complete> resyn_mc;
  cut_rewriting_params ps;
  ps.cut_enumeration_ps.cut_size = 4;

  std::ofstream jf("mockturtle_xag_results.json");
  jf << "[\n";
  for (size_t idx = 0; idx < cases.size(); ++idx) {
    auto& c = cases[idx];
    size_t ni = 0, no = 0, sa = 0, sx = 0, sxn = 0, sn = 0;
    auto orig = load_slp(c.file, ni, no, sa, sx, sxn, sn);
    auto st0 = measure(orig);
    std::cout << "=== " << c.name << " (SLP AND=" << sa << " XOR+XNOR=" << (sx+sxn) << " NOT=" << sn
              << " | XAG init AND=" << st0.and_g << " XOR=" << st0.xor_g << " AD=" << st0.and_d << " GD=" << st0.gate_d << ") ===" << std::endl;

    auto t0 = std::chrono::steady_clock::now();
    xag_network cur = orig;

    // Pass 1: XAG constant-fanin + dont-care optimization
    cur = xag_constant_fanin_optimization(cur);
    cur = cleanup_dangling(cur);
    auto st1 = measure(cur);
    std::cout << "  after xag_constant_fanin: AND=" << st1.and_g << " XOR=" << st1.xor_g << " AD=" << st1.and_d << " GD=" << st1.gate_d << std::endl;

    // Pass 2: 3 rounds of MC-cost 4-cut XAG NPN rewriting (xag_complete)
    for (int r = 1; r <= 3; ++r) {
      cut_rewriting_with_compatibility_graph(cur, resyn_mc, ps, nullptr, mc_cost<xag_network>());
      cur = cleanup_dangling(cur);
      auto str = measure(cur);
      std::cout << "  after cut_rewriting(mc) r" << r << ": AND=" << str.and_g << " XOR=" << str.xor_g << " AD=" << str.and_d << " GD=" << str.gate_d << std::endl;
    }

    // Pass 3: zero-gain MC cut rewriting + final MC cut rewriting
    cut_rewriting_params ps_zg = ps;
    ps_zg.allow_zero_gain = true;
    cut_rewriting_with_compatibility_graph(cur, resyn_mc, ps_zg, nullptr, mc_cost<xag_network>());
    cur = cleanup_dangling(cur);
    cut_rewriting_with_compatibility_graph(cur, resyn_mc, ps, nullptr, mc_cost<xag_network>());
    cur = cleanup_dangling(cur);
    auto stf = measure(cur);
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    bool eq = sim_equiv(orig, cur);
    std::cout << "  FINAL mockturtle XAG: AND=" << stf.and_g << " XOR=" << stf.xor_g << " TOT=" << stf.total_g
              << " AD=" << stf.and_d << " GD=" << stf.gate_d << " sim64_eq=" << (eq ? "true" : "false")
              << " (" << secs << "s)" << std::endl;

    jf << "  {\"name\": \"" << c.name << "\", \"slp_and\": " << sa << ", \"slp_xor_xnor\": " << (sx+sxn) << ", \"slp_not\": " << sn
       << ", \"xag_init\": {\"and\": " << st0.and_g << ", \"xor\": " << st0.xor_g << ", \"and_depth\": " << st0.and_d << ", \"gate_depth\": " << st0.gate_d << "}"
       << ", \"xag_after_const_fanin\": {\"and\": " << st1.and_g << ", \"xor\": " << st1.xor_g << ", \"and_depth\": " << st1.and_d << ", \"gate_depth\": " << st1.gate_d << "}"
       << ", \"xag_final\": {\"and\": " << stf.and_g << ", \"xor\": " << stf.xor_g << ", \"total_and_xor\": " << stf.total_g << ", \"and_depth\": " << stf.and_d << ", \"gate_depth\": " << stf.gate_d << "}"
       << ", \"sim64_equiv\": " << (eq ? "true" : "false") << ", \"seconds\": " << secs << "}"
       << (idx + 1 < cases.size() ? "," : "") << "\n";
  }
  jf << "]\n";
  std::cout << "DONE_MOCKTURTLE_XAG" << std::endl;
  return 0;
}
