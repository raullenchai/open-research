// Standalone independent verifier. No repository code is included or invoked.
// Build: clang++ -O3 -std=c++17 src/independent_bdd_verifier.cpp -lz -o independent_bdd_verifier
// Specification: https://csrc.nist.gov/pubs/fips/180-4/final (sections 4.1.2, 4.2.2, 5.3.3, 6.2.2).
// Inputs are 32-bit words, least-significant bit first within each word.
// Variable-IV inputs put eight IV words before sixteen message words.
// Simulation proposes cuts; ONLY canonical ROBDD equality certifies them.
// Failed optional cuts are removed together after each pass, then induction restarts.
// Resource exhaustion is an error, never evidence of equivalence.
#include <zlib.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <queue>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace independent {
using Wire = uint32_t;
using Edge = uint32_t;
constexpr Wire absent = std::numeric_limits<Wire>::max();
void require(bool yes, const std::string& why) { if (!yes) throw std::runtime_error(why); }
enum class Op { Zero, One, Input, And, Xor, Xnor, Not };
struct Node { Op op; Wire a=0, b=0; int bit=0; uint32_t depth=0; };
struct Circuit {
    std::vector<Node> nodes{{Op::Zero}, {Op::One}};
    std::vector<Wire> inputs, outputs, checkpoints, ordinary_checkpoints;
    std::vector<std::array<Wire,32>> auxiliary_checkpoints;
    std::vector<std::string> names{"0", "1"};
    std::map<Wire,std::pair<int,size_t>> checkpoint_positions;
    size_t checkpoint_words=0;
    size_t gates=0;
    Wire input(const std::string& name) {
        Wire w=static_cast<Wire>(nodes.size());
        nodes.push_back({Op::Input, static_cast<Wire>(inputs.size()), 0, int(inputs.size()%32), 0});
        inputs.push_back(w); names.push_back(name); return w;
    }
    Wire gate(Op op, Wire a, Wire b, int bit, const std::string& name="") {
        require(nodes.size()<absent, "too many wires");
        Wire w=static_cast<Wire>(nodes.size());
        require(a<w && b<w, "non-topological circuit construction");
        nodes.push_back({op,a,b,bit,1+std::max(nodes[a].depth,nodes[b].depth)});
        names.push_back(name); ++gates; return w;
    }
};
std::string trim(std::string s) {
    auto a=s.find_first_not_of(" \t\r\n");
    if (a==std::string::npos) return "";
    return s.substr(a,s.find_last_not_of(" \t\r\n")-a+1);
}
std::vector<std::string> tokens(const std::string& s) {
    std::istringstream in(s); std::vector<std::string> out; std::string t;
    while(in>>t) out.push_back(t); return out;
}
// gzgets handles both gzip and transparent uncompressed input. Lines may be
// much longer than the buffer (notably the Internal declaration).
struct Reader {
    gzFile f=nullptr;
    explicit Reader(const std::string& path):f(gzopen(path.c_str(),"rb")) { require(f, "cannot open "+path); }
    ~Reader() { if(f) gzclose(f); }
    bool line(std::string& out) {
        out.clear(); char buffer[8192];
        for (;;) {
            char* p=gzgets(f,buffer,sizeof(buffer));
            if(!p) {
                int code=Z_OK; const char* msg=gzerror(f,&code);
                require(code==Z_OK || code==Z_STREAM_END,"gzip read error: "+std::string(msg));
                return !out.empty();
            }
            out+=p;
            require(out.size()<=64*1024*1024, "line exceeds 64 MiB");
            if(!out.empty() && out.back()=='\n') return true;
        }
    }
    void close() { auto old=f; f=nullptr; require(gzclose(old)==Z_OK,"gzip close error"); }
};
std::vector<std::string> declarations(const std::string& text) {
    static const std::regex name("[A-Za-z_][A-Za-z_0-9]*");
    static const std::regex range("([A-Za-z_][A-Za-z_0-9]*?)([0-9]+):([A-Za-z_][A-Za-z_0-9]*?)([0-9]+)");
    std::vector<std::string> result;
    for(const auto& t:tokens(text)) {
        std::smatch m;
        if(t.find(':')==std::string::npos) {
            require(std::regex_match(t,name),"invalid wire name: "+t); result.push_back(t);
        } else {
            require(std::regex_match(t,m,range),"invalid wire range: "+t);
            require(m[1].str()==m[3].str(),"mixed range prefixes");
            uint64_t first=std::stoull(m[2]), last=std::stoull(m[4]);
            require(first<=last && last-first<=1000000 && last<10000000,"invalid range bounds");
            for(uint64_t i=first;i<=last;++i) result.push_back(m[1].str()+std::to_string(i));
        }
    }
    return result;
}
Circuit parse(const std::string& file) {
    Reader in(file); Circuit c; std::string line; size_t line_no=0;
    int state=0; std::map<std::string,std::vector<std::string>> decl;
    std::unordered_set<std::string> declared;
    std::unordered_map<std::string,Wire> defined{{"0",0},{"1",1}};
    bool syntax=false;
    try {
        while(in.line(line)) {
            ++line_no; line=trim(line);
            if(line.rfind("%NCFF",0)==0) require(line.rfind("%NCFF-0.1-2026 ",0)==0,"unsupported NCFF header");
            line=trim(line.substr(0,line.find_first_of("#%"))); if(line.empty()) continue;
            auto t=tokens(line);
            if(state==0) {
                require(t.size()==3 && t[0]=="begin" && t[1]=="circuit" &&
                        std::regex_match(t[2],std::regex("[A-Za-z_0-9.+=-]+")),"invalid circuit header");
                state=1;
            } else if(state==1 && line=="begin SLP") {
                require(syntax && decl.size()==3,"missing declarations");
                require(decl["Inputs"].size()==512 || decl["Inputs"].size()==768,"expected 512 or 768 inputs");
                require(decl["Outputs"].size()==256,"expected exactly 256 outputs");
                for(const auto& d:decl) for(const auto& n:d.second)
                    require(declared.insert(n).second,"duplicate declaration: "+n);
                for(const auto& n:decl["Inputs"]) defined.emplace(n,c.input(n));
                state=2;
            } else if(state==1) {
                auto colon=line.find(':'); require(colon!=std::string::npos,"expected declaration");
                auto key=trim(line.substr(0,colon)), value=trim(line.substr(colon+1));
                if(key=="GateSyntax") {
                    require(!syntax && (value=="GateName Output Inputs" || value=="GateName Outputs Inputs"),"invalid GateSyntax"); syntax=true;
                } else {
                    require(key=="Inputs" || key=="Outputs" || key=="Internal","unknown declaration");
                    require(!decl.count(key),"repeated declaration"); decl[key]=declarations(value);
                }
            } else if(state==2 && line=="end SLP") state=3;
            else if(state==2) {
                require(t.size()>=3,"short gate instruction"); Op op;
                if(t[0]=="AND") op=Op::And;
                else if(t[0]=="XOR") op=Op::Xor;
                else if(t[0]=="XNOR") op=Op::Xnor;
                else if(t[0]=="NOT") op=Op::Not;
                else throw std::runtime_error("unsupported gate: "+t[0]);
                require(t.size()==(op==Op::Not?3u:4u),"wrong gate arity");
                require(declared.count(t[1]) && !defined.count(t[1]),"undeclared or multiply assigned destination");
                require(defined.count(t[2]),"undefined/forward operand (DAG violation)");
                if(op!=Op::Not) require(defined.count(t[3]),"undefined/forward operand (DAG violation)");
                Wire a=defined.at(t[2]), b=op==Op::Not?a:defined.at(t[3]);
                defined.emplace(t[1],c.gate(op,a,b,0,t[1]));
            } else if(state==3 && line=="end circuit") state=4;
            else throw std::runtime_error("unexpected syntax or trailing circuit");
        }
        require(state==4,"truncated circuit");
        require(defined.size()==declared.size()+2,"declared wires left undefined");
        for(const auto& n:decl["Outputs"]) c.outputs.push_back(defined.at(n));
        in.close();
    } catch(const std::exception& e) { throw std::runtime_error(file+":"+std::to_string(line_no)+": "+e.what()); }
    return c;
}

constexpr std::array<uint32_t,8> IV={0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19};
constexpr std::array<uint32_t,64> K={
0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2};
using Word=std::array<Wire,32>;
std::vector<int> output_order(bool variable) {
    std::vector<int> order;
    if(!variable) order={96,64,160,161};
    for(int i=0;i<256;++i) if(variable || (i!=96 && i!=64 && i!=160 && i!=161)) order.push_back(i);
    return order;
}
struct Builder {
    Circuit c;
    Wire binary(Op op, Wire a, Wire b, int bit) {
        if(op==Op::Xor) {
            if(a==b) return 0; if(a==0) return b; if(b==0) return a;
        }
        if(op==Op::And) {
            if(a==b) return a; if(a==0 || b==0) return 0;
            if(a==1) return b; if(b==1) return a;
        }
        return c.gate(op,a,b,bit);
    }
    Word constant(uint32_t x) { Word w{}; for(int i=0;i<32;++i) w[i]=(x>>i)&1u; return w; }
    Word word_input() { Word w{}; for(auto& b:w) b=c.input("in"+std::to_string(c.inputs.size())); return w; }
    Word mark(Word w,bool auxiliary=false) {
        if(auxiliary) c.auxiliary_checkpoints.push_back(w);
        const size_t group=c.checkpoint_words++;
        for(int bit=0;bit<32;++bit) {
            Wire b=w[bit];
            if(b<=1 || c.nodes[b].op==Op::Input) continue;
            // Simplified gates may alias an operand tagged with a different
            // bit (notably a carry). Record the checkpoint word position.
            c.checkpoint_positions.emplace(b,std::make_pair(bit,group));
            c.checkpoints.push_back(b);
            if(!auxiliary) c.ordinary_checkpoints.push_back(b);
        }
        return w;
    }
    Word bxor(const Word& a,const Word& b) { Word w{}; for(int i=0;i<32;++i) w[i]=binary(Op::Xor,a[i],b[i],i); return w; }
    Word band(const Word& a,const Word& b) { Word w{}; for(int i=0;i<32;++i) w[i]=binary(Op::And,a[i],b[i],i); return w; }
    Word rotate(const Word& a,int n) { Word w{}; for(int i=0;i<32;++i) w[i]=a[(i+n)%32]; return w; }
    Word shift(const Word& a,int n) { Word w{}; for(int i=0;i+n<32;++i) w[i]=a[i+n]; return w; }
    Word sigma(const Word& a,int x,int y,int z,bool small=false) {
        return mark(bxor(bxor(rotate(a,x),rotate(a,y)),small?shift(a,z):rotate(a,z)));
    }
    Word add(const Word& a,const Word& b) {
        Word w{}; Wire carry=0;
        for(int i=0;i<32;++i) {
            Wire p=binary(Op::Xor,a[i],b[i],i);
            w[i]=binary(Op::Xor,p,carry,i);
            if(i<31) carry=binary(Op::Xor,binary(Op::And,a[i],b[i],i),binary(Op::And,p,carry,i),i);
        }
        return w;
    }
    // Carry-save reduction is built independently from the full-adder identity;
    // the final carry propagation is a bit-level ripple DAG.
    Word sum(std::vector<Word> terms) {
        while(terms.size()>2) {
            Word a=terms.back(); terms.pop_back(); Word b=terms.back(); terms.pop_back();
            Word d=terms.back(); terms.pop_back(); Word s{}, carry{};
            for(int i=0;i<32;++i) {
                Wire p=binary(Op::Xor,a[i],b[i],i);
                s[i]=binary(Op::Xor,p,d[i],i);
                if(i<31) carry[i+1]=binary(Op::Xor,binary(Op::And,a[i],b[i],i),binary(Op::And,p,d[i],i),i);
            }
            terms.push_back(s); terms.push_back(carry);
        }
        return add(terms[0],terms[1]);
    }
    Circuit build(bool variable) {
        std::array<Word,8> initial{}, state{}; std::array<Word,64> w{};
        for(int i=0;i<8;++i) initial[i]=variable?word_input():constant(IV[i]);
        for(int i=0;i<16;++i) w[i]=word_input();
        state=initial;
        for(int r=0;r<64;++r) {
            if(r>=16) {
                Word s0w=sigma(w[r-15],7,18,3,true), s1w=sigma(w[r-2],17,19,10,true);
                w[r]=sum({w[r-16],s0w,w[r-7],s1w});
                // These last two sums deliberately remain inside round obligations.
                if(r<62) mark(w[r]);
            }
            auto a=state[0], b=state[1], d=state[3], e=state[4], f=state[5], g=state[6], h=state[7];
            Word s1=sigma(e,6,11,25), s0=sigma(a,2,13,22);
            Word ch=mark(bxor(g,band(e,bxor(f,g))));
            Word maj=mark(bxor(band(a,b),band(bxor(a,b),state[2])));
            // (h + Sigma1(e) + Ch + (K-1) + W) + 1 is exactly T1.
            // Both shifted and ordinary T1 are actual ancestors of round outputs.
            Word minus=mark(sum({h,s1,ch,constant(K[r]-1u),w[r]}),true); // T1m1
            Word t1=mark(add(minus,constant(1)),true); // T1
            Word t2=add(s0,maj);
            Word next_e;
            if(r==63) {
                Word plus;
                if(variable) plus=mark(add(t1,initial[4]),true); // T1iv4
                else {
                    Word ivminus=mark(add(minus,initial[4]),true); // T1iv4m1
                    plus=mark(add(ivminus,constant(1)),true); // T1iv4
                }
                next_e=mark(add(d,plus)); // Includes the final IV[4] feed-forward.
            } else next_e=mark(add(d,t1));
            state={mark(add(t1,t2)),a,b,state[2],next_e,e,f,g};
        }
        std::array<Word,8> digest{};
        for(int i=0;i<8;++i) digest[i]=(i==4)?state[i]:add(state[i],initial[i]);
        for(int bit:output_order(variable)) c.outputs.push_back(digest[bit/32][bit%32]);
        std::sort(c.checkpoints.begin(),c.checkpoints.end());
        c.checkpoints.erase(std::unique(c.checkpoints.begin(),c.checkpoints.end()),c.checkpoints.end());
        return std::move(c);
    }
};

using Lanes=std::array<uint64_t,32>;
uint64_t random64(uint64_t& state) {
    uint64_t z=(state+=UINT64_C(0x9e3779b97f4a7c15));
    z=(z^(z>>30))*UINT64_C(0xbf58476d1ce4e5b9);
    z=(z^(z>>27))*UINT64_C(0x94d049bb133111eb);
    return z^(z>>31);
}
std::vector<Lanes> simulation_inputs(size_t n) {
    uint64_t seed=UINT64_C(0x494e444550534841); std::vector<Lanes> x(n);
    for(auto& w:x) for(auto& lane:w) lane=random64(seed); return x;
}
std::vector<Lanes> simulate(const Circuit& c,const std::vector<Lanes>& input) {
    require(input.size()==c.inputs.size(),"simulation input width mismatch");
    std::vector<Lanes> v(c.nodes.size()); v[1].fill(~uint64_t(0));
    for(Wire w=2;w<c.nodes.size();++w) {
        const auto& n=c.nodes[w];
        if(n.op==Op::Input) { v[w]=input[n.a]; continue; }
        for(size_t j=0;j<32;++j) {
            uint64_t a=v[n.a][j], b=v[n.b][j];
            switch(n.op) {
                case Op::And:v[w][j]=a&b;break;
                case Op::Xor:v[w][j]=a^b;break;
                case Op::Xnor:v[w][j]=~(a^b);break;
                case Op::Not:v[w][j]=~a;break;
                default:throw std::runtime_error("invalid simulation opcode");
            }
        }
    }
    return v;
}
// Separate scalar evaluator used to replay the concrete negative witness.
std::vector<uint8_t> evaluate(const Circuit& c,const std::vector<uint8_t>& input) {
    require(input.size()==c.inputs.size(),"scalar input width mismatch");
    std::vector<uint8_t> v(c.nodes.size()); v[1]=1;
    for(Wire w=2;w<c.nodes.size();++w) {
        const auto& n=c.nodes[w]; uint8_t a=v[n.a], b=v[n.b];
        switch(n.op) {
            case Op::Input:v[w]=input.at(n.a);break;
            case Op::And:v[w]=a&b;break;
            case Op::Xor:v[w]=a^b;break;
            case Op::Xnor:v[w]=1^(a^b);break;
            case Op::Not:v[w]=1^a;break;
            default:throw std::runtime_error("invalid scalar opcode");
        }
    }
    std::vector<uint8_t> out; for(auto w:c.outputs) out.push_back(v[w]); return out;
}

struct Triple {
    uint32_t a,b,c;
    bool operator==(const Triple& o) const { return a==o.a && b==o.b && c==o.c; }
};
struct TripleHash {
    size_t operator()(const Triple& t) const {
        uint64_t h=uint64_t(t.a)*UINT64_C(0x9e3779b185ebca87);
        h^=uint64_t(t.b)*UINT64_C(0xc2b2ae3d27d4eb4f);
        h^=uint64_t(t.c)*UINT64_C(0x165667b19e3779f9); return size_t(h^(h>>32));
    }
};
struct BDD {
    // Edge 0 is false, edge 1 true. Node i has edge 2*i.
    // Every stored hi is regular. Complement normalization is performed BEFORE
    // unique lookup; recursive ITE is the sole Boolean combination algorithm.
    struct Branch { uint32_t var; Edge lo,hi; };
    std::vector<Branch> nodes{{std::numeric_limits<uint32_t>::max(),0,0}};
    std::unordered_map<Triple,Edge,TripleHash> unique,computed;
    size_t node_limit=8000000; // fail closed, bounded memory
    Edge make(uint32_t var,Edge lo,Edge hi) {
        if(lo==hi) return lo;
        Edge sign=hi&1u; lo^=sign; hi^=sign;
        Triple key{var,lo,hi}; auto it=unique.find(key);
        if(it!=unique.end()) return it->second^sign;
        require(nodes.size()<node_limit,"ROBDD node limit exceeded (inconclusive)");
        Edge edge=static_cast<Edge>(nodes.size()*2); nodes.push_back({var,lo,hi});
        unique.emplace(key,edge); return edge^sign;
    }
    uint32_t top(Edge e) const { return nodes.at(e>>1).var; }
    Edge cofactor(Edge e,uint32_t var,bool high) const {
        if(top(e)!=var) return e;
        const auto& n=nodes[e>>1]; return (high?n.hi:n.lo)^(e&1u);
    }
    Edge ite(Edge f,Edge g,Edge h) {
        if(f==0) return h; if(f==1) return g; if(g==h) return g;
        if(g==1 && h==0) return f; if(g==0 && h==1) return f^1u;
        if(f&1u) { f^=1u; std::swap(g,h); }
        Edge sign=g&1u; g^=sign; h^=sign;
        Triple key{f,g,h}; auto it=computed.find(key);
        if(it!=computed.end()) return it->second^sign;
        uint32_t v=std::min({top(f),top(g),top(h)});
        Edge lo=ite(cofactor(f,v,false),cofactor(g,v,false),cofactor(h,v,false));
        Edge hi=ite(cofactor(f,v,true),cofactor(g,v,true),cofactor(h,v,true));
        Edge result=make(v,lo,hi);
        if(computed.size()>node_limit) computed.clear();
        computed.emplace(key,result); return result^sign;
    }
    Edge variable(uint32_t v) { return make(v,0,1); }
    Edge land(Edge a,Edge b) { return ite(a,b,0); }
    Edge lxor(Edge a,Edge b) { return ite(a,b^1u,b); }
    Edge lxnor(Edge a,Edge b) { return ite(a,b,b^1u); }
    Edge lnot(Edge a) { return ite(a,0,1); }
};

struct Pair { Wire candidate,reference; bool complement=false; uint32_t stage=0; bool enabled=true; };
struct LaneHash {
    size_t operator()(const Lanes& a) const {
        uint64_t h=UINT64_C(0xcbf29ce484222325);
        for(auto x:a) { h^=x; h*=UINT64_C(0x100000001b3); h^=h>>29; } return size_t(h);
    }
};
Lanes canonical_signature(Lanes s) { if(s[0]&1u) for(auto& w:s) w=~w; return s; }
bool is_constant_signature(const Lanes& s) {
    for(auto w:s) if(w!=0) return false;
    return true;
}
std::vector<Pair> propose(const Circuit& a,const Circuit& b,const std::vector<Lanes>& av,const std::vector<Lanes>& bv) {
    std::unordered_set<Lanes,LaneHash> candidate_signatures;
    for(Wire w=2;w<a.nodes.size();++w) if(a.nodes[w].op!=Op::Input) {
        auto sig=canonical_signature(av[w]);
        if(!is_constant_signature(sig)) candidate_signatures.insert(sig);
    }

    // Auxiliary T1m1/T1/T1iv4 (and any T1iv4m1 word) must have
    // nearly complete word coverage before any of their bits become cuts.
    std::unordered_set<Wire> eligible(b.ordinary_checkpoints.begin(),b.ordinary_checkpoints.end());
    std::unordered_set<Wire> auxiliary;
    for(const auto& word:b.auxiliary_checkpoints) {
        size_t matches=0;
        for(auto r:word) {
            auxiliary.insert(r);
            if(r>1 && b.nodes[r].op!=Op::Input) {
                auto sig=canonical_signature(bv[r]);
                if(!is_constant_signature(sig) && candidate_signatures.count(sig)) ++matches;
            }
        }
        if(matches>=28) eligible.insert(word.begin(),word.end());
    }
    // Keep one canonical (earliest topological) reference checkpoint per
    // signature, including complements. Never consume later equivalent
    // checkpoints for duplicate candidate wires: that can reverse cut order.
    std::unordered_map<Lanes,Wire,LaneHash> buckets;
    for(auto r:b.checkpoints) {
        if(auxiliary.count(r) && !eligible.count(r)) continue;
        auto sig=canonical_signature(bv[r]);
        if(is_constant_signature(sig)) continue;
        auto inserted=buckets.emplace(sig,r);
        if(!inserted.second) inserted.first->second=std::min(inserted.first->second,r);
    }
    std::unordered_set<Wire> used; std::vector<Pair> pairs;
    for(Wire w=2;w<a.nodes.size();++w) {
        if(a.nodes[w].op==Op::Input) continue;
        auto it=buckets.find(canonical_signature(av[w])); if(it==buckets.end()) continue;
        Wire r=it->second;
        if(!used.insert(r).second) continue;
        bool complement=((av[w][0]^bv[r][0])&1u)!=0;
        pairs.push_back({w,r,complement,0,true});
    }
    return pairs;
}
struct Index {
    std::vector<int> a,b;
    Index(const Circuit& ca,const Circuit& cb,const std::vector<Pair>& p):a(ca.nodes.size(),-1),b(cb.nodes.size(),-1) {
        for(size_t i=0;i<p.size();++i) if(p[i].enabled) {
            require(a[p[i].candidate]<0 && b[p[i].reference]<0,"non-bijective cut index");
            a[p[i].candidate]=int(i); b[p[i].reference]=int(i);
        }
    }
};
// Dependencies include the nearest cuts in BOTH DAGs. A topological sort of
// their union provides a common strict stage order when possible. A cycle in
// proposed correspondence is not evidence of inequivalence: schedule residual
// pairs in reference topological order and expand any unverified boundaries.
// Only obligation(), never this scheduling heuristic, certifies a pair.
std::vector<int> assign_stages(const Circuit& a,const Circuit& b,std::vector<Pair>& pairs,size_t& /*rejected*/) {
    {
        Index index(a,b,pairs); size_t n=pairs.size();
        std::vector<std::vector<int>> users(n); std::vector<size_t> degree(n);
        auto dependencies=[&](const Circuit& c,const std::vector<int>& map,Wire root,std::set<int>& found) {
            std::vector<Wire> stack; const auto& r=c.nodes[root];
            if(r.op!=Op::Input && root>1) { stack.push_back(r.a); stack.push_back(r.b); }
            std::unordered_set<Wire> seen;
            while(!stack.empty()) {
                Wire w=stack.back(); stack.pop_back(); if(!seen.insert(w).second || w<2) continue;
                if(map[w]>=0) { found.insert(map[w]); continue; }
                const auto& nd=c.nodes[w]; if(nd.op!=Op::Input) { stack.push_back(nd.a); stack.push_back(nd.b); }
            }
        };
        for(size_t i=0;i<n;++i) if(pairs[i].enabled) {
            std::set<int> deps;
            dependencies(a,index.a,pairs[i].candidate,deps); dependencies(b,index.b,pairs[i].reference,deps);
            degree[i]=deps.size(); for(int d:deps) users[d].push_back(int(i)); pairs[i].stage=1;
        }
        std::queue<int> ready; for(size_t i=0;i<n;++i) if(pairs[i].enabled && degree[i]==0) ready.push(int(i));
        std::vector<int> order;
        while(!ready.empty()) {
            int i=ready.front(); ready.pop(); order.push_back(i);
            for(int u:users[i]) {
                pairs[u].stage=std::max(pairs[u].stage,pairs[i].stage+1);
                if(--degree[u]==0) ready.push(u);
            }
        }
        std::vector<int> residual;
        uint32_t last_stage=0;
        for(int i:order) last_stage=std::max(last_stage,pairs[i].stage);
        for(size_t i=0;i<n;++i) if(pairs[i].enabled && degree[i]) residual.push_back(int(i));
        std::sort(residual.begin(),residual.end(),[&](int x,int y) {
            return pairs[x].reference<pairs[y].reference;
        });
        for(int i:residual) { pairs[i].stage=++last_stage; order.push_back(i); }
        std::stable_sort(order.begin(),order.end(),[&](int x,int y){return pairs[x].stage<pairs[y].stage;});
        return order;
    }
}
struct Cone { std::vector<Wire> gates; std::set<int> cuts; };
Cone extract(const Circuit& c,Wire root,const std::vector<int>& map,const std::vector<uint8_t>& allowed) {
    Cone out; std::vector<Wire> stack{root}; std::unordered_set<Wire> seen;
    while(!stack.empty()) {
        Wire w=stack.back(); stack.pop_back(); if(w<2 || !seen.insert(w).second) continue;
        int p=map[w];
        if(p>=0 && allowed[p]) { out.cuts.insert(p); continue; }
        const auto& nd=c.nodes[w]; if(nd.op==Op::Input) continue;
        out.gates.push_back(w); stack.push_back(nd.a); stack.push_back(nd.b);
    }
    std::sort(out.gates.begin(),out.gates.end()); return out;
}
struct ProofStats { size_t obligations=0,rejected=0,outputs=0,restarts=0; uint64_t nodes=0; };
struct Check { bool equal; uint64_t nodes; };
Check obligation(const Circuit& a,const Circuit& b,Wire ar,Wire br,bool sign,
                 const std::vector<Pair>& pairs,const Index& index,const std::vector<uint8_t>& verified,uint32_t stage) {
    std::vector<uint8_t> allowed(pairs.size());
    for(size_t i=0;i<pairs.size();++i) allowed[i]=pairs[i].enabled && verified[i] && pairs[i].stage<stage;
    Cone ac,bc;
    // A simple intersection is insufficient: expanding an unmatched boundary
    // can expose another boundary on just one side. Iterate to a fixed point.
    // Do not create BDD variables until BOTH final cones stop at the same pairs;
    // a union would introduce independent, unconstrained one-sided leaves.
    for(;;) {
        ac=extract(a,ar,index.a,allowed); bc=extract(b,br,index.b,allowed);
        std::vector<int> unmatched;
        std::set_symmetric_difference(ac.cuts.begin(),ac.cuts.end(),bc.cuts.begin(),bc.cuts.end(),std::back_inserter(unmatched));
        if(unmatched.empty()) break;
        uint32_t max_stage=0;
        for(int p:unmatched) max_stage=std::max(max_stage,pairs[p].stage);
        for(int p:unmatched) if(pairs[p].stage==max_stage) allowed[p]=0;
    }
    require(ac.cuts==bc.cuts,"asymmetric frontier");
    BDD bdd;
    std::vector<Edge> ae(a.nodes.size(),absent),be(b.nodes.size(),absent);
    ae[0]=be[0]=0; ae[1]=be[1]=1;
    struct Variable { int bit; size_t group; Wire reference; int kind; size_t id; };
    std::vector<Variable> vars;
    // Include only primary inputs actually used in the two extracted cones.
    std::set<size_t> input_ids;
    auto inputs_used=[&](const Circuit& c,Wire root,const Cone& cone) {
        auto visit=[&](Wire w) { if(c.nodes[w].op==Op::Input) input_ids.insert(c.nodes[w].a); };
        visit(root); for(auto w:cone.gates) { visit(c.nodes[w].a); visit(c.nodes[w].b); }
    };
    inputs_used(a,ar,ac); inputs_used(b,br,bc);
    for(auto i:input_ids) vars.push_back({int(i%32),i/32,b.inputs[i],0,i});
    for(int p:ac.cuts) {
        Wire r=pairs[p].reference;
        auto position=b.checkpoint_positions.find(r);
        int bit=position==b.checkpoint_positions.end()?b.nodes[r].bit:position->second.first;
        size_t group=position==b.checkpoint_positions.end()?size_t(r):position->second.second;
        vars.push_back({bit%32,b.inputs.size()/32+group,r,1,size_t(p)});
    }
    // Interleave ALL operands by bit before word group. Pair IDs follow the
    // candidate's gate order and must not determine the reference word order.
    std::sort(vars.begin(),vars.end(),[](const Variable& x,const Variable& y) {
        if(x.bit!=y.bit) return x.bit<y.bit;
        if(x.group!=y.group) return x.group<y.group;
        return x.reference<y.reference;
    });
    for(uint32_t i=0;i<vars.size();++i) {
        Edge edge=bdd.variable(i); auto v=vars[i];
        if(v.kind==0) { ae[a.inputs[v.id]]=edge; be[b.inputs[v.id]]=edge; }
        else { const auto& p=pairs[v.id]; be[p.reference]=edge; ae[p.candidate]=edge^Edge(p.complement); }
    }
    auto build=[&](const Circuit& c,const Cone& cone,std::vector<Edge>& edges,Wire root) {
        for(auto w:cone.gates) {
            const auto& nd=c.nodes[w]; Edge x=edges[nd.a],y=edges[nd.b];
            require(x!=absent && y!=absent,"unbound ROBDD cone operand");
            switch(nd.op) {
                case Op::And:edges[w]=bdd.land(x,y);break;
                case Op::Xor:edges[w]=bdd.lxor(x,y);break;
                case Op::Xnor:edges[w]=bdd.lxnor(x,y);break;
                case Op::Not:edges[w]=bdd.lnot(x);break;
                default:throw std::runtime_error("invalid ROBDD opcode");
            }
        }
        require(edges[root]!=absent,"unbound ROBDD root"); return edges[root];
    };
    Edge x=build(a,ac,ae,ar),y=build(b,bc,be,br);
    return {x==(y^Edge(sign)),bdd.nodes.size()-1};
}
ProofStats prove(const Circuit& a,const Circuit& b,std::vector<Pair>& pairs) {
    ProofStats stats;
    for(;;) {
        auto order=assign_stages(a,b,pairs,stats.rejected); Index index(a,b,pairs);
        std::vector<uint8_t> verified(pairs.size()); size_t passed=0;
        std::vector<int> failed;
        for(int i:order) {
            const auto& p=pairs[i];
            auto check=obligation(a,b,p.candidate,p.reference,p.complement,pairs,index,verified,p.stage);
            stats.nodes+=check.nodes;
            if(!check.equal) {
                // Leave the pass index stable, but never assume a failed cut.
                failed.push_back(i);
                std::cerr<<"Reject optional cut "<<i<<"; queued for end of pass\n";
                continue;
            }
            verified[i]=1; ++passed;
            if(passed%1024==0) std::cerr<<"Verified "<<passed<<" / "<<order.size()<<" cut obligations\n";
        }
        if(!failed.empty()) {
            for(int i:failed) pairs[i].enabled=false;
            stats.rejected+=failed.size(); ++stats.restarts;
            std::cerr<<"Disabled "<<failed.size()<<" optional cuts; restarting proof once\n";
            continue;
        }
        for(size_t i=0;i<256;++i) {
            auto check=obligation(a,b,a.outputs.at(i),b.outputs.at(i),false,pairs,index,verified,std::numeric_limits<uint32_t>::max());
            stats.nodes+=check.nodes;
            require(check.equal,"primary output "+std::to_string(i)+" ROBDD mismatch; equivalence NOT established");
            ++stats.outputs;
        }
        stats.obligations=passed+stats.outputs; return stats;
    }
}

// Exact affine normalization supplies an optional bridge to a packaged SLP.
// Symbols denote primary inputs or previously defined AND expressions. XOR
// forms are canonical bitsets; symbol zero is the constant one. Simulations
// propose replacements only. Every nontrivial replacement needs ROBDD equality.
using Form=std::vector<uint64_t>;
void trim_form(Form& f) { while(!f.empty() && !f.back()) f.pop_back(); }
Form form_xor(Form a,const Form& b) {
    a.resize(std::max(a.size(),b.size()));
    for(size_t i=0;i<b.size();++i) a[i]^=b[i];
    trim_form(a); return a;
}
Form symbol(uint32_t i) { Form f(i/64+1); f[i/64]=uint64_t(1)<<(i%64); return f; }
bool form_bit(const Form& f,uint32_t i) { return i/64<f.size() && ((f[i/64]>>(i%64))&1u); }
uint32_t highest(const Form& f) { require(!f.empty(),"empty affine pivot"); return uint32_t((f.size()-1)*64+63-__builtin_clzll(f.back())); }
size_t form_weight(const Form& f) { size_t n=0; for(auto w:f) n+=__builtin_popcountll(w); return n; }
struct AffineNormalizer {
    using Product=std::pair<Form,Form>;
    uint32_t next;
    std::map<Product,uint32_t> atoms;
    std::map<uint32_t,Product> definitions;
    explicit AffineNormalizer(size_t inputs):next(uint32_t(inputs+1)) {}
    Form product(Form a,Form b) {
        bool sa=form_bit(a,0),sb=form_bit(b,0);
        if(sa) a=form_xor(a,symbol(0)); if(sb) b=form_xor(b,symbol(0));
        Form result;
        if(!a.empty() && !b.empty()) {
            if(a==b) result=a;
            else {
                Product key=a<b?Product{a,b}:Product{b,a};
                auto it=atoms.find(key);
                if(it==atoms.end()) {
                    uint32_t id=next++; definitions.emplace(id,key);
                    it=atoms.emplace(std::move(key),id).first;
                }
                result=symbol(it->second);
            }
        }
        // (a+s)(b+t) = ab + s*b + t*a + s*t over Boolean GF(2).
        if(sa) result=form_xor(result,b); if(sb) result=form_xor(result,a);
        if(sa && sb) result=form_xor(result,symbol(0));
        return result;
    }
    bool equivalent(const Form& a,const Form& target,uint64_t& created) const {
        std::set<uint32_t> expanded;
        for(int attempt=0;attempt<5;++attempt) {
            BDD bdd; bdd.node_limit=50000;
            struct Basis { Form value; uint64_t coefficient; };
            std::map<uint32_t,Basis> basis;
            std::map<Form,Edge> cache;
            uint32_t dimensions=0,remaining=0;
            std::function<Edge(const Form&)> evaluate_form=[&](const Form& original)->Edge {
                auto old=cache.find(original); if(old!=cache.end()) return old->second;
                Form f=original; Edge out=form_bit(f,0)?1:0;
                if(out) f=form_xor(f,symbol(0));
                for(auto atom:expanded) if(form_bit(f,atom)) {
                    f=form_xor(f,symbol(atom)); const auto& d=definitions.at(atom);
                    out=bdd.lxor(out,bdd.land(evaluate_form(d.first),evaluate_form(d.second)));
                }
                if(!f.empty()) remaining=std::max(remaining,highest(f));
                uint64_t coefficient=0;
                // Independent linear forms become BDD variables. Elimination
                // preserves every GF(2) relation among the large affine forms.
                while(!f.empty()) {
                    auto pivot=highest(f); auto it=basis.find(pivot);
                    if(it!=basis.end()) { f=form_xor(f,it->second.value); coefficient^=it->second.coefficient; }
                    else {
                        require(dimensions<64,"affine basis limit exceeded");
                        uint64_t bit=uint64_t(1)<<dimensions++;
                        basis.emplace(pivot,Basis{f,bit}); coefficient^=bit; break;
                    }
                }
                while(coefficient) {
                    uint32_t bit=__builtin_ctzll(coefficient); coefficient&=coefficient-1;
                    out=bdd.lxor(out,bdd.variable(bit));
                }
                cache.emplace(original,out); return out;
            };
            try {
                Edge left=evaluate_form(a),right=evaluate_form(target);
                created+=bdd.nodes.size()-1;
                if(left==right) return true;
            } catch(const std::runtime_error& e) {
                // A resource-limited proposed replacement is simply not used.
                if(std::string(e.what())!="ROBDD node limit exceeded (inconclusive)") throw;
                created+=bdd.nodes.size()-1; return false;
            }
            if(!definitions.count(remaining)) return false;
            expanded.insert(remaining);
        }
        return false;
    }
};
ProofStats affine_bridge(const Circuit& candidate,const Circuit& reference) {
    require(candidate.inputs.size()==reference.inputs.size(),"bridge input width mismatch");
    require(candidate.outputs.size()==reference.outputs.size(),"bridge output width mismatch");
    AffineNormalizer normal(candidate.inputs.size()); ProofStats stats;
    auto lanes=simulation_inputs(candidate.inputs.size());
    std::unordered_map<Lanes,Form,LaneHash> proposals;
    auto normalize=[&](const Circuit& c,bool original) {
        auto sim=simulate(c,lanes); std::vector<Form> forms(c.nodes.size()); forms[1]=symbol(0);
        for(size_t i=0;i<c.inputs.size();++i) forms[c.inputs[i]]=symbol(uint32_t(i+1));
        for(Wire w=2;w<c.nodes.size();++w) {
            const auto& n=c.nodes[w]; if(n.op==Op::Input) continue;
            switch(n.op) {
                case Op::And:forms[w]=normal.product(forms[n.a],forms[n.b]);break;
                case Op::Xor:forms[w]=form_xor(forms[n.a],forms[n.b]);break;
                case Op::Xnor:forms[w]=form_xor(form_xor(forms[n.a],forms[n.b]),symbol(0));break;
                case Op::Not:forms[w]=form_xor(forms[n.a],symbol(0));break;
                default:throw std::runtime_error("invalid affine opcode");
            }
            auto sig=canonical_signature(sim[w]); bool sign=(sim[w][0]&1u)!=0;
            if(original) {
                Form value=sign?form_xor(forms[w],symbol(0)):forms[w];
                auto it=proposals.find(sig);
                if(it==proposals.end()) proposals.emplace(sig,std::move(value));
                else if(form_weight(value)<form_weight(it->second)) it->second=std::move(value);
            } else if(!is_constant_signature(sig)) {
                auto it=proposals.find(sig);
                if(it!=proposals.end()) {
                    Form target=sign?form_xor(it->second,symbol(0)):it->second;
                    if(forms[w]!=target && normal.equivalent(forms[w],target,stats.nodes)) {
                        forms[w]=std::move(target); ++stats.obligations;
                    }
                }
            }
        }
        std::vector<Form> outputs; for(auto w:c.outputs) outputs.push_back(std::move(forms[w]));
        return outputs;
    };
    auto expected=normalize(reference,true),actual=normalize(candidate,false);
    for(size_t i=0;i<actual.size();++i) {
        require(actual[i]==expected[i],"affine bridge output mismatch (inconclusive)");
        ++stats.outputs; ++stats.obligations;
    }
    return stats;
}

std::string bits_hex(const std::vector<uint8_t>& bits) {
    require(bits.size()%32==0,"non-word bit vector"); std::ostringstream out;
    out<<std::hex<<std::setfill('0');
    for(size_t i=0;i<bits.size();i+=32) { uint32_t w=0; for(int j=0;j<32;++j) w|=uint32_t(bits[i+j])<<j; out<<std::setw(8)<<w; }
    return out.str();
}
void self_test() {
    // Exercise every three-variable function and every binary function pair;
    // ITE additionally tests a selected set of third operands for each pair.
    BDD bdd; std::array<Edge,256> functions{};
    std::function<Edge(unsigned,unsigned,unsigned)> truth=[&](unsigned table,unsigned level,unsigned prefix)->Edge {
        if(level==3) return (table>>prefix)&1u;
        Edge lo=truth(table,level+1,prefix),hi=truth(table,level+1,prefix|(1u<<level));
        return bdd.make(level,lo,hi);
    };
    for(unsigned t=0;t<256;++t) functions[t]=truth(t,0,0);
    std::set<Edge> distinct(functions.begin(),functions.end()); require(distinct.size()==256,"BDD canonicality self-test");
    for(unsigned f=0;f<256;++f) {
        require(bdd.lnot(functions[f])==functions[f^255u],"BDD NOT self-test");
        for(unsigned g=0;g<256;++g) {
            require(bdd.land(functions[f],functions[g])==functions[f&g],"BDD AND self-test");
            require(bdd.lxor(functions[f],functions[g])==functions[f^g],"BDD XOR self-test");
            require(bdd.lxnor(functions[f],functions[g])==functions[(f^g)^255u],"BDD XNOR self-test");
            // Several third operands cover constants, complements and variables.
            for(unsigned h:{0u,255u,170u,204u,240u,f^255u,g^255u})
                require(bdd.ite(functions[f],functions[g],functions[h])==functions[(f&g)|((f^255u)&h)],"BDD ITE self-test");
        }
    }
    for(size_t i=1;i<bdd.nodes.size();++i) require(!(bdd.nodes[i].hi&1u),"BDD regular-hi invariant");
    {
        // Exercise affine dependence, complement signs, nonlinear expansion,
        // and rejection independently of simulation's proposed matches.
        AffineNormalizer normal(3); auto x=symbol(1),y=symbol(2),z=symbol(3);
        auto left=normal.product(form_xor(x,y),z);
        auto right=form_xor(normal.product(x,z),normal.product(y,z));
        uint64_t nodes=0;
        require(normal.equivalent(left,right,nodes),"affine distributivity self-test");
        require(!normal.equivalent(left,form_xor(right,symbol(0)),nodes),"affine mismatch self-test");
        require(normal.product(form_xor(x,symbol(0)),y)==form_xor(normal.product(x,y),y),
                "affine complement normalization self-test");
        Circuit a,b;
        Wire ax=a.input("x"),ay=a.input("y"),az=a.input("z");
        Wire bx=b.input("x"),by=b.input("y"),bz=b.input("z");
        Wire ar=a.gate(Op::And,a.gate(Op::Xor,ax,ay,0),az,0);
        Wire br=b.gate(Op::Xor,b.gate(Op::And,bx,bz,0),b.gate(Op::And,by,bz,0),0);
        a.outputs.assign(256,ar); b.outputs.assign(256,br);
        require(affine_bridge(a,b).outputs==256,"affine bridge self-test");
        b.outputs[255]=b.gate(Op::Not,br,br,0);
        bool rejected=false;
        try { affine_bridge(a,b); } catch(const std::runtime_error&) { rejected=true; }
        require(rejected,"affine bridge omitted-output negative self-test");
    }
    {
        // Equivalent roots with a cut reachable on ONLY the candidate side.
        // x XOR (x AND y) == x AND NOT(y). The reference cut is deliberately
        // dangling and complemented. It must be expanded, never substituted
        // on just one side. Also check the strict earlier-stage condition.
        Circuit a,b;
        Wire ax=a.input("x"),ay=a.input("y"),bx=b.input("x"),by=b.input("y");
        Wire ac=a.gate(Op::And,ax,ay,0),br=b.gate(Op::And,bx,by,0);
        Wire bc=b.gate(Op::Not,br,br,0);
        Wire ar=a.gate(Op::Xor,ax,ac,0),ny=b.gate(Op::Not,by,by,0);
        Wire rr=b.gate(Op::And,bx,ny,0);
        std::vector<Pair> pairs{{ac,bc,true,1,true}}; Index index(a,b,pairs);
        require(obligation(a,b,ac,bc,true,pairs,index,{0},1).equal,"signed cut self-test");
        require(obligation(a,b,ar,rr,false,pairs,index,{1},2).equal,"symmetric frontier self-test");
        std::vector<Pair> reversed{{bc,ac,true,1,true}}; Index reverse_index(b,a,reversed);
        require(obligation(b,a,rr,ar,false,reversed,reverse_index,{1},2).equal,
                "reference-only frontier self-test");
        require(!obligation(a,b,ar,rr,true,pairs,index,{1},2).equal,
                "symmetric frontier mismatch self-test");
        require(obligation(a,b,ar,rr,false,pairs,index,{1},1).equal,"strict cut stage self-test");
        // A simulated false positive must be rejected before any output proof.
        a.outputs.assign(256,ac); b.outputs.assign(256,br);
        std::vector<Pair> wrong{{ac,bc,false,0,true}};
        auto stats=prove(a,b,wrong);
        require(stats.rejected==1 && stats.outputs==256 && !wrong[0].enabled,"cut rejection/restart self-test");
    }
    {
        // Each individual DAG is acyclic, but crossed proposed pairs induce a
        // cycle in the combined dependency graph. Schedule both, but neither
        // may be trusted until its own ROBDD obligation succeeds.
        Circuit a,b; Wire ax=a.input("x"),bx=b.input("x");
        Wire a1=a.gate(Op::Not,ax,ax,0),a2=a.gate(Op::Not,a1,a1,0);
        Wire b1=b.gate(Op::Not,bx,bx,0),b2=b.gate(Op::Not,b1,b1,0);
        std::vector<Pair> crossed{{a1,b2,false,0,true},{a2,b1,false,0,true}};
        size_t rejected=0;
        auto order=assign_stages(a,b,crossed,rejected);
        require(order.size()==2 && rejected==0 && crossed[1].stage<crossed[0].stage,
                "cyclic cut scheduling self-test");
        Index index(a,b,crossed);
        for(int i:order) require(!obligation(a,b,crossed[i].candidate,crossed[i].reference,
                                            false,crossed,index,{0,0},crossed[i].stage).equal,
                                 "cyclic false proposal self-test");
    }
    {
        // Independent failures must all be rejected in one pass/restart.
        Circuit a,b; Wire ax=a.input("x"),bx=b.input("x");
        std::vector<Pair> wrong;
        for(int i=0;i<100;++i) {
            Wire ar=a.gate(Op::Not,ax,ax,0),br=b.gate(Op::Xor,bx,0,0);
            wrong.push_back({ar,br,false,0,true});
        }
        a.outputs.assign(256,ax); b.outputs.assign(256,bx);
        auto stats=prove(a,b,wrong);
        require(stats.rejected==100 && stats.restarts==1 && stats.outputs==256,
                "batched cut rejection self-test");
        for(const auto& p:wrong) require(!p.enabled,"failed cut remains enabled");
    }
    {
        // Auxiliary words need 28 matching bit positions; arbitrary internal
        // wires are not eligible. Duplicate signatures use the earliest cut,
        // even if checkpoints were supplied in reverse order.
        Circuit a,b; Word word{};
        for(int i=0;i<32;++i) { a.input("x"); b.input("x"); }
        for(int i=0;i<32;++i) {
            word[i]=b.gate(Op::Not,b.inputs[i],b.inputs[i],i);
            if(i<27) a.gate(Op::Not,a.inputs[i],a.inputs[i],i);
        }
        b.checkpoints.assign(word.begin(),word.end());
        b.auxiliary_checkpoints.push_back(word);
        auto inputs=simulation_inputs(32);
        auto proposals=[&]() { return propose(a,b,simulate(a,inputs),simulate(b,inputs)); };
        require(proposals().empty(),"27-bit auxiliary checkpoint self-test");
        a.gate(Op::Not,a.inputs[27],a.inputs[27],27);
        require(proposals().size()==28,"28-bit auxiliary checkpoint self-test");
        a.gate(Op::Not,a.inputs[0],a.inputs[0],0);
        Wire later=b.gate(Op::Xor,word[0],0,0);
        b.checkpoints.insert(b.checkpoints.begin(),later);
        b.ordinary_checkpoints.push_back(later);
        auto pairs=proposals();
        require(pairs.size()==28 && pairs.front().reference==word[0],"earliest checkpoint self-test");
        size_t rejected=0;
        require(assign_stages(a,b,pairs,rejected).size()==28 && rejected==0,
                "canonical checkpoint stage self-test");
        b.checkpoints.clear();
        require(proposals().empty(),"checkpoint-only proposal self-test");
    }
    {
        // A word-major ordering makes even a two-word 32-bit carry cone
        // exponential. Reversing operands also changes construction order.
        Builder a,b;
        Word ax=a.word_input(),ay=a.word_input(),bx=b.word_input(),by=b.word_input();
        Word ar=a.add(ax,ay),br=b.add(by,bx);
        std::vector<Pair> pairs; Index index(a.c,b.c,pairs);
        auto check=obligation(a.c,b.c,ar[31],br[31],false,pairs,index,{},1);
        require(check.equal && check.nodes<5000,"interleaved 32-bit adder self-test");
        // A simplified bit can retain an operand's old gate tag. The marked
        // word's position, rather than that tag, defines its frontier order.
        Word alias{}; alias[7]=ar[3]; a.mark(alias);
        require(a.c.checkpoint_positions.at(ar[3]).first==7,
                "checkpoint bit-position self-test");
    }
    for(bool variable:{false,true}) {
        Circuit c=Builder{}.build(variable); std::vector<uint8_t> input(c.inputs.size());
        std::array<uint32_t,16> block{}; block[0]=0x61626380; block[15]=24;
        size_t offset=0;
        if(variable) { for(uint32_t w:IV) for(int j=0;j<32;++j) input[offset++]=(w>>j)&1u; }
        for(uint32_t w:block) for(int j=0;j<32;++j) input[offset++]=(w>>j)&1u;
        auto out=evaluate(c,input); std::vector<uint8_t> standard(256); auto order=output_order(variable);
        for(size_t j=0;j<256;++j) standard[order[j]]=out[j];
        require(bits_hex(standard)=="ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad","SHA-256 abc reference anchor failed");
    }
}
struct Negative { Wire gate=0; size_t output=0; std::string input,actual,expected; uint64_t nodes=0; };
Negative negative_control(const Circuit& original,const Circuit& reference,const std::vector<Pair>& pairs,
                          const std::vector<Lanes>& inputs,const std::vector<Lanes>& reference_values) {
    Circuit mutant=original; std::vector<uint8_t> live(original.nodes.size()); std::vector<Wire> stack=original.outputs;
    while(!stack.empty()) {
        Wire w=stack.back(); stack.pop_back(); if(w<2 || live[w]) continue; live[w]=1;
        auto n=original.nodes[w]; if(n.op!=Op::Input) { stack.push_back(n.a); stack.push_back(n.b); }
    }
    uint32_t maxdepth=0; for(auto w:original.outputs) maxdepth=std::max(maxdepth,original.nodes[w].depth);
    std::vector<Wire> choices;
    for(Wire w=2;w<original.nodes.size();++w) {
        auto n=original.nodes[w];
        if(live[w] && (n.op==Op::Xor || n.op==Op::Xnor) && n.depth>maxdepth/3 && n.depth<2*maxdepth/3) choices.push_back(w);
    }
    std::sort(choices.begin(),choices.end(),[&](Wire x,Wire y) {
        auto distance=[&](Wire w){return std::abs(int64_t(original.nodes[w].depth)-int64_t(maxdepth/2));};
        return distance(x)!=distance(y)?distance(x)<distance(y):x<y;
    });
    require(!choices.empty(),"negative control: no live deep XOR/XNOR gate");
    Negative result; bool found=false;
    // Find a single observable mutation; never combine gate changes.
    for(size_t attempt=0;attempt<std::min<size_t>(choices.size(),64);++attempt) {
        Wire w=choices[attempt]; Op saved=mutant.nodes[w].op;
        mutant.nodes[w].op=saved==Op::Xor?Op::Xnor:Op::Xor;
        auto mv=simulate(mutant,inputs);
        for(size_t o=0;o<256 && !found;++o) for(size_t j=0;j<32 && !found;++j) {
            uint64_t difference=mv[mutant.outputs[o]][j]^reference_values[reference.outputs[o]][j];
            if(!difference) continue;
            unsigned bit=0; while(((difference>>bit)&1u)==0) ++bit;
            std::vector<uint8_t> witness(inputs.size());
            for(size_t k=0;k<inputs.size();++k) witness[k]=(inputs[k][j]>>bit)&1u;
            auto actual=evaluate(mutant,witness),expected=evaluate(reference,witness),unmutated=evaluate(original,witness);
            require(unmutated==expected && actual!=expected && actual[o]!=expected[o],"negative control witness replay failed");
            result.gate=w; result.output=o; result.input=bits_hex(witness);
            result.actual=bits_hex(actual); result.expected=bits_hex(expected); found=true;
        }
        if(found) break; mutant.nodes[w].op=saved;
    }
    require(found,"negative control: no concrete output counterexample found");
    // Replay the original proof certificate. Earlier cuts are reverified on the
    // MUTANT; stop at the first unequal ROBDD. No failed cut is assumed true.
    Index index(mutant,reference,pairs); std::vector<int> order;
    for(size_t i=0;i<pairs.size();++i) if(pairs[i].enabled) order.push_back(int(i));
    std::stable_sort(order.begin(),order.end(),[&](int x,int y){return pairs[x].stage<pairs[y].stage;});
    std::vector<uint8_t> verified(pairs.size()); bool caught=false;
    for(int i:order) {
        auto p=pairs[i]; auto check=obligation(mutant,reference,p.candidate,p.reference,p.complement,pairs,index,verified,p.stage);
        result.nodes+=check.nodes; if(!check.equal) { caught=true; break; } verified[i]=1;
    }
    if(!caught) for(size_t i=0;i<256;++i) {
        auto check=obligation(mutant,reference,mutant.outputs[i],reference.outputs[i],false,pairs,index,verified,std::numeric_limits<uint32_t>::max());
        result.nodes+=check.nodes; if(!check.equal) { caught=true; break; }
    }
    require(caught,"negative control: ROBDD failed to detect mutation"); return result;
}
std::string quote(const std::string& s) {
    std::ostringstream out; out<<'"';
    for(unsigned char ch:s) {
        if(ch=='"' || ch=='\\') out<<'\\'<<ch;
        else if(ch<32) out<<"\\u"<<std::hex<<std::setw(4)<<std::setfill('0')<<unsigned(ch)<<std::dec;
        else out<<ch;
    }
    out<<'"'; return out.str();
}
void emit(const std::string& json,const std::string& path) {
    if(!path.empty()) { std::ofstream f(path); require(bool(f),"cannot write JSON report: "+path); f<<json<<'\n'; f.close(); require(bool(f),"JSON report write failed"); }
    std::cout<<json<<'\n';
}
} // namespace independent

int main(int argc,char** argv) {
    using namespace independent;
    std::string file,json,via; bool requested_self_test=false,negative=false;
    auto start=std::chrono::steady_clock::now();
    try {
        for(int i=1;i<argc;++i) {
            std::string arg=argv[i];
            if(arg=="--self-test") requested_self_test=true;
            else if(arg=="--negative-control") negative=true;
            else if(arg=="--via") { require(i+1<argc,"--via needs a path"); via=argv[++i]; }
            else if(arg=="--json") { require(i+1<argc,"--json needs a path"); json=argv[++i]; }
            else if(arg=="--help") {
                std::cout<<"Usage: independent_bdd_verifier [--self-test] [--negative-control] [--via original.slp.gz] [--json out.json] <circuit.slp.gz|circuit.slp>\n"
                         <<"--self-test may also run alone. Reference/BDD self-tests always precede verification.\n"; return 0;
            } else { require(!arg.empty() && arg[0]!='-' && file.empty(),"unexpected argument: "+arg); file=arg; }
        }
        require(!file.empty() || (requested_self_test && !negative),"provide a circuit or standalone --self-test");
        require(file.empty() || file!=json,"JSON path must not overwrite input circuit");
        require(via.empty() || (!file.empty() && !negative), "--via requires a candidate and excludes --negative-control");
        self_test(); std::cerr<<"Reference abc anchors (both interfaces) and ROBDD self-tests passed\n";
        if(file.empty()) { emit("{\"status\":\"SELF_TEST_PASSED\",\"self_test_passed\":true}",json); return 0; }
        Circuit candidate=parse(file),reference=Builder{}.build(candidate.inputs.size()==768);
        ProofStats bridge_stats;
        Circuit intermediate;
        if(!via.empty()) {
            intermediate=parse(via);
            bridge_stats=affine_bridge(candidate,intermediate);
            std::cerr<<"Affine/ROBDD bridge verified "<<bridge_stats.outputs<<" outputs\n";
        }
        const Circuit& proof_candidate=via.empty()?candidate:intermediate;
        auto inputs=simulation_inputs(candidate.inputs.size());
        auto cv=simulate(proof_candidate,inputs),rv=simulate(reference,inputs);
        auto pairs=propose(proof_candidate,reference,cv,rv);
        cv.clear(); cv.shrink_to_fit();
        std::cerr<<"Proposed "<<pairs.size()<<" signed cutpairs using 2048 deterministic lanes\n";
        auto stats=prove(proof_candidate,reference,pairs);
        Negative nc; if(negative) nc=negative_control(candidate,reference,pairs,inputs,rv);
        double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        std::ostringstream out;
        out<<"{\n  \"status\": \"UNIVERSALLY_EQUIVALENT\",\n  \"file\": "<<quote(file)
           <<",\n  \"n_inputs\": "<<candidate.inputs.size()<<",\n  \"n_outputs\": "<<candidate.outputs.size()
           <<",\n  \"gates\": "<<candidate.gates<<",\n  \"obligations_verified\": "<<(stats.obligations+bridge_stats.obligations)
           <<",\n  \"cut_rejections\": "<<stats.rejected<<",\n  \"outputs_verified\": "<<stats.outputs
           <<",\n  \"bdd_nodes_created\": "<<(stats.nodes+bridge_stats.nodes)<<",\n  \"seconds\": "<<std::setprecision(9)<<seconds
           <<",\n  \"self_test_passed\": true";
        if(!via.empty()) out<<",\n  \"via_file\": "<<quote(via)
            <<",\n  \"via_obligations_verified\": "<<stats.obligations
            <<",\n  \"via_outputs_verified\": "<<stats.outputs
            <<",\n  \"via_cut_rejections\": "<<stats.rejected
            <<",\n  \"bridge_method\": \"Exact affine normalization with ROBDD-proved substitutions\""
            <<",\n  \"bridge_obligations_verified\": "<<bridge_stats.obligations
            <<",\n  \"bridge_outputs_verified\": "<<bridge_stats.outputs
            <<",\n  \"bridge_bdd_nodes_created\": "<<bridge_stats.nodes;
        if(negative) out<<",\n  \"negative_control\": {\"passed\":true,\"robdd_caught\":true,\"counterexample_replayed\":true,"
            <<"\"gate_wire\":"<<quote(candidate.names[nc.gate])<<",\"gate_index\":"<<nc.gate
            <<",\"flipped_from\":"<<quote(candidate.nodes[nc.gate].op==Op::Xor?"XOR":"XNOR")
            <<",\"output_index\":"<<nc.output<<",\"input_words_hex\":"<<quote(nc.input)
            <<",\"actual_output_interface_words_hex\":"<<quote(nc.actual)<<",\"expected_output_interface_words_hex\":"<<quote(nc.expected)
            <<",\"bdd_nodes_created\":"<<nc.nodes<<"}";
        out<<"\n}"; emit(out.str(),json); return 0;
    } catch(const std::exception& e) {
        std::cerr<<"Verification failed: "<<e.what()<<'\n';
        try { emit("{\"status\":\"ERROR\",\"file\":"+quote(file)+",\"error\":"+quote(e.what())+"}",json==file?"":json); } catch(...) {}
        return 1;
    }
}
