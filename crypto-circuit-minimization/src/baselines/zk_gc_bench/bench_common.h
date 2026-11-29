#pragma once
#include <chrono>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <vector>
using namespace emp;
using Clock = std::chrono::steady_clock;
inline void require(bool b, const char *msg) { if(!b) throw std::runtime_error(msg); }
struct Vector { std::string in, out; };
int run_benchmark(int argc, char **argv) {
    require(argc == 7, "usage: bench party port circuit vectors N result.json");
    const int party=std::stoi(argv[1]), port=std::stoi(argv[2]), n=std::stoi(argv[5]);
    BristolFormat circuit(argv[3]);
    std::ifstream vf(argv[4]); std::vector<Vector> vectors; Vector v;
    while(vf >> v.in >> v.out) vectors.push_back(v);
    require(vectors.size()>=16, "missing vectors");
    int ands=0,xors=0,invs=0;
    for(int i=0;i<circuit.num_gate;++i) {
        int op=circuit.gates[4*i+3];
        ands+=op==AND_GATE; xors+=op==XOR_GATE; invs+=op==NOT_GATE;
    }
    auto compute = [&](const Vector &vec, bool plain) {
        require(int(vec.in.size())==circuit.n1 && int(vec.out.size())==circuit.n3,"width");
        std::vector<Bit> in(circuit.n1),out(circuit.n3);
        for(int i=0;i<circuit.n1;++i) {
#ifdef BENCH_ZK
            int owner=ALICE;
#else
            // Equal private input split exercises both direct labels and OT.
            int owner=i<circuit.n1/2 ? ALICE : BOB;
#endif
            in[i]=Bit(vec.in[i]=='1',plain?PUBLIC:owner);
        }
        circuit.compute(out.data(),in.data(),in.data());
        for(int i=0;i<circuit.n3;++i)
            require(out[i].reveal<bool>(PUBLIC)==(vec.out[i]=='1'),"digest mismatch");
    };
    setup_plain_prot(false, "");
    for(const auto &vec:vectors) compute(vec,true);
    finalize_plain_prot();
    if(party==0) { std::cout << "PLAINTEXT PASS " << vectors.size() << std::endl; return 0; }
    NetIO io(party==ALICE?nullptr:"127.0.0.1",port);
    // A barrier precedes timing; its direct NetIO bytes are not in counter.
    io.sync();
    const auto before=io.counter;
    auto start=Clock::now();
#ifdef BENCH_ZK
    BoolIO<NetIO> bio(&io,party==ALICE); BoolIO<NetIO>* ios[]={&bio};
    setup_zk_bool<BoolIO<NetIO>>(ios,1,party);
#else
    setup_semi_honest(&io,party);
#endif
    auto setup_end=Clock::now();
    for(int j=0;j<n;++j) compute(vectors[j%vectors.size()],false);
#ifdef BENCH_ZK
    require(!finalize_zk_bool<BoolIO<NetIO>>(),"ZK authentication failure");
    bio.flush();
#else
    finalize_semi_honest();
#endif
    io.flush();
    // Both parties must finish checking before either records completion.
    io.sync();
    auto end=Clock::now();
    double ms=std::chrono::duration<double,std::milli>(end-start).count();
    double setup_ms=std::chrono::duration<double,std::milli>(setup_end-start).count();
    std::ofstream f(argv[6]);
    f<<std::setprecision(12)<<"{\"party\":"<<party<<",\"N\":"<<n
     <<",\"wall_ms\":"<<ms<<",\"setup_ms\":"<<setup_ms
     <<",\"bytes_sent\":"<<(io.counter-before)<<",\"num_gate\":"<<circuit.num_gate
     <<",\"num_wire\":"<<circuit.num_wire<<",\"AND\":"<<ands
     <<",\"XOR\":"<<xors<<",\"INV\":"<<invs
     <<",\"plaintext_vectors\":"<<vectors.size()<<",\"status\":\"PASS\"}\n";
    return 0;
}
