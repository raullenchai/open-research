// QECCOPSZ record core. CPU and CUDA call exactly the same apply() function.
// Compile executable: clang++ -O3 -std=c++17 -x c++ cuda_qeccopsz_eval.cu
// Compile library: add -shared -fPIC -DQECC_LIBRARY (nvcc: -Xcompiler -fPIC).
#include <cstdint>
#include <cstring>
#include <vector>
#include <iostream>
#include <new>
#ifdef __CUDACC__
#include <cuda_runtime.h>
#define HD __host__ __device__
#else
#define HD
#endif
using U = uint64_t;
constexpr U NONE = ~U(0);
struct Op { uint32_t kind, pad; U c2, c1, t, bit, cond, reg; };
static_assert(sizeof(Op)==56, "QECCOPSZ ABI");
struct Shake { U a[25]; U pos; };
HD U rol(U x, unsigned n) { return n ? (x<<n)|(x>>(64-n)) : x; }
HD void keccak(U *s) {
    const U rc[24]={0x1ULL,0x8082ULL,0x800000000000808aULL,0x8000000080008000ULL,
    0x808bULL,0x80000001ULL,0x8000000080008081ULL,0x8000000000008009ULL,
    0x8aULL,0x88ULL,0x80008009ULL,0x8000000aULL,0x8000808bULL,
    0x800000000000008bULL,0x8000000000008089ULL,0x8000000000008003ULL,
    0x8000000000008002ULL,0x8000000000000080ULL,0x800aULL,0x800000008000000aULL,
    0x8000000080008081ULL,0x8000000000008080ULL,0x80000001ULL,0x8000000080008008ULL};
    const unsigned rot[25]={0,1,62,28,27,36,44,6,55,20,3,10,43,25,39,41,45,15,21,8,18,2,61,56,14};
    for(int r=0;r<24;++r) {
        U c[5],d[5],b[25];
        for(int x=0;x<5;++x)c[x]=s[x]^s[x+5]^s[x+10]^s[x+15]^s[x+20];
        for(int x=0;x<5;++x)d[x]=c[(x+4)%5]^rol(c[(x+1)%5],1);
        for(int y=0;y<5;++y)for(int x=0;x<5;++x)
            b[y+5*((2*x+3*y)%5)]=rol(s[x+5*y]^d[x],rot[x+5*y]);
        for(int y=0;y<5;++y)for(int x=0;x<5;++x)
            s[x+5*y]=b[x+5*y]^((~b[(x+1)%5+5*y])&b[(x+2)%5+5*y]);
        s[0]^=rc[r];
    }
}
void shake_init(Shake &s,const unsigned char *p,size_t n) {
    std::memset(&s,0,sizeof(s));
    for(size_t i=0;i<n;++i) { s.a[s.pos/8]^=U(p[i])<<(8*(s.pos%8));
        if(++s.pos==136){keccak(s.a);s.pos=0;} }
    s.a[s.pos/8]^=U(0x1f)<<(8*(s.pos%8)); s.a[16]^=U(0x80)<<56;
    keccak(s.a);s.pos=0;
}
HD U draw(Shake &s) {
    if(s.pos==136){keccak(s.a);s.pos=0;}
    U v=s.a[s.pos/8]; s.pos+=8;return v;
}
struct State { Shake rng; U phase,tof,base,depth,stack[64]; };
HD unsigned pop(U x) {
#ifdef __CUDA_ARCH__
    return __popcll(x);
#else
    return __builtin_popcountll(x);
#endif
}
// q and b are wire-major for coalesced access by adjacent GPU threads.
HD void apply(const Op *ops,size_t n,U *q,U *b,State &s,size_t stride,size_t lane) {
#define Q(i) q[(i)*stride+lane]
#define B(i) b[(i)*stride+lane]
    for(size_t j=0;j<n;++j){ const Op &o=ops[j];
        U en=s.base; if(o.cond!=NONE) en&=B(o.cond);
        if(o.kind==13||o.kind==14)s.tof+=pop(en);
        switch(o.kind){
        case 0:s.phase^=en;break;
        case 3:B(o.bit)^=en;break;
        case 4:B(o.bit)&=~en;break;
        case 5:B(o.bit)|=en;break;
        case 6:Q(o.t)^=en;break;
        case 7:s.phase^=Q(o.t)&en;break;
        case 8:Q(o.t)^=Q(o.c1)&en;break;
        case 9:s.phase^=Q(o.t)&Q(o.c1)&en;break;
        case 10:{U v=(Q(o.t)^Q(o.c1))&en;Q(o.t)^=v;Q(o.c1)^=v;break;}
        case 11:case 12:{ U r=draw(s.rng);s.phase^=Q(o.t)&r&en;Q(o.t)&=~en;
            if(o.kind==12)B(o.bit)=(B(o.bit)&~en)|(r&en);break;}
        case 13:Q(o.t)^=Q(o.c1)&Q(o.c2)&en;break;
        case 14:s.phase^=Q(o.t)&Q(o.c1)&Q(o.c2)&en;break;
        case 15:s.stack[s.depth++]=s.base;s.base&=B(o.cond);break;
        case 16:s.base=s.stack[--s.depth];break;
        default:break; // register declarations/debug annotations
        }
    }
#undef Q
#undef B
}
#ifdef __CUDACC__
__global__ void kernel(const Op *ops,size_t n,U *q,U *b,State *s,size_t batches){
    size_t i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<batches)apply(ops,n,q,b,s[i],batches,i);
}
#endif
struct Context {
    size_t nq,nb,batches; bool gpu; U *q=nullptr,*b=nullptr;State *s=nullptr;
    std::vector<U> hq,hb;std::vector<State> hs;
    size_t depth=0;
    ~Context(){
#ifdef __CUDACC__
        if(gpu){cudaFree(q);cudaFree(b);cudaFree(s);}
#endif
    }
};
extern "C" {
int qecc_cuda(){
#ifdef __CUDACC__
    int n=0;return cudaGetDeviceCount(&n)==cudaSuccess && n>0;
#else
    return 0;
#endif
}
// Export aligned SHAKE states; the AUDIT mode advances one continuous XOF.
int qecc_rng(U *out,size_t batches,const unsigned char *msg,size_t len,U skip,U gap,int independent){
    if(skip%8||gap%8)return 1;
    Shake s;shake_init(s,msg,len);
    for(U j=0;j<skip/8;++j)draw(s);
    for(size_t i=0;i<batches;++i){
        if(independent){std::vector<unsigned char> m(msg,msg+len);
            for(unsigned k=0;k<8;++k)m.push_back((i>>(k*8))&255);
            shake_init(s,m.data(),m.size());}
        std::memcpy(out+26*i,&s,sizeof(s));
        if(!independent && i+1<batches)for(U j=0;j<gap/8;++j)draw(s);
    }return 0;
}
void *qecc_create(size_t nq,size_t nb,size_t batches,const U *q,const U *b,const U *rng,int gpu){
    if(!nq||!nb||!batches|| (gpu&&!qecc_cuda()))return nullptr;
    Context *c=nullptr;
    try {c=new Context; c->nq=nq;c->nb=nb;c->batches=batches;c->gpu=gpu;
        c->hq.assign(q,q+nq*batches);c->hb.assign(b,b+nb*batches);c->hs.resize(batches);
        for(size_t i=0;i<batches;++i){c->hs[i]={};std::memcpy(&c->hs[i].rng,rng+26*i,sizeof(Shake));c->hs[i].base=NONE;}
#ifdef __CUDACC__
        if(gpu){
            if(cudaMalloc(&c->q,c->hq.size()*8)!=cudaSuccess || cudaMalloc(&c->b,c->hb.size()*8)!=cudaSuccess ||
               cudaMalloc(&c->s,batches*sizeof(State))!=cudaSuccess){delete c;return nullptr;}
            if(cudaMemcpy(c->q,q,c->hq.size()*8,cudaMemcpyHostToDevice)!=cudaSuccess ||
               cudaMemcpy(c->b,b,c->hb.size()*8,cudaMemcpyHostToDevice)!=cudaSuccess ||
               cudaMemcpy(c->s,c->hs.data(),batches*sizeof(State),cudaMemcpyHostToDevice)!=cudaSuccess){delete c;return nullptr;}
        }else
#endif
        {c->q=c->hq.data();c->b=c->hb.data();c->s=c->hs.data();}
        return c;
    }catch(...){delete c;return nullptr;}
}
// Validate host-side before either target can dereference a malformed record.
int qecc_chunk(void *ptr,const Op *ops,size_t n){
    auto &c=*static_cast<Context*>(ptr);size_t depth=c.depth;
    for(size_t j=0;j<n;++j){const Op &o=ops[j];
        if(o.kind>17||o.pad)return 1;
        if((o.c2!=NONE&&o.c2>=c.nq)||(o.c1!=NONE&&o.c1>=c.nq)||(o.t!=NONE&&o.t>=c.nq)||
           (o.bit!=NONE&&o.bit>=c.nb)||(o.cond!=NONE&&o.cond>=c.nb))return 2;
        if(o.kind>=6&&o.kind<=14&&o.t==NONE)return 2;
        if((o.kind==8||o.kind==9||o.kind==10||o.kind==13||o.kind==14)&&o.c1==NONE)return 2;
        if((o.kind==13||o.kind==14)&&o.c2==NONE)return 2;
        if(((o.kind>=3&&o.kind<=5)||o.kind==12)&&o.bit==NONE)return 2;
        if(o.kind==15){if(o.cond==NONE||++depth>64)return 3;}
        if(o.kind==16){if(!depth)return 3;--depth;}
    }
#ifdef __CUDACC__
    if(c.gpu){Op *d=nullptr;if(cudaMalloc(&d,n*sizeof(Op))!=cudaSuccess)return 4;
        auto e=cudaMemcpy(d,ops,n*sizeof(Op),cudaMemcpyHostToDevice);
        if(e==cudaSuccess){kernel<<<(c.batches+127)/128,128>>>(d,n,c.q,c.b,c.s,c.batches);e=cudaDeviceSynchronize();}
        cudaFree(d);if(e!=cudaSuccess)return 5;
    }else
#endif
    {for(size_t i=0;i<c.batches;++i)apply(ops,n,c.q,c.b,c.s[i],c.batches,i);}
    c.depth=depth;return 0;
}
int qecc_finish(void *ptr,U *q,U *b,U *phase,U *tof){
    auto &c=*static_cast<Context*>(ptr);if(c.depth)return 3;
#ifdef __CUDACC__
    if(c.gpu){
        if(cudaMemcpy(c.hq.data(),c.q,c.hq.size()*8,cudaMemcpyDeviceToHost)!=cudaSuccess ||
           cudaMemcpy(c.hb.data(),c.b,c.hb.size()*8,cudaMemcpyDeviceToHost)!=cudaSuccess ||
           cudaMemcpy(c.hs.data(),c.s,c.batches*sizeof(State),cudaMemcpyDeviceToHost)!=cudaSuccess)return 5;
    }
#endif
    std::memcpy(q,c.hq.data(),c.hq.size()*8);std::memcpy(b,c.hb.data(),c.hb.size()*8);
    for(size_t i=0;i<c.batches;++i){phase[i]=c.hs[i].phase;tof[i]=c.hs[i].tof;}return 0;
}
// Checkpoint ABI: complete wire arrays, SHAKE state, phase/counters and stack.
size_t qecc_state_words(){return sizeof(State)/sizeof(U);}
int qecc_snapshot(void *ptr,U *q,U *b,U *state,int restore){
    auto &c=*static_cast<Context*>(ptr);
    if(restore){
        std::memcpy(c.hq.data(),q,c.hq.size()*8);std::memcpy(c.hb.data(),b,c.hb.size()*8);
        std::memcpy(c.hs.data(),state,c.batches*sizeof(State));
        c.depth=c.hs[0].depth;
        if(c.depth>64)return 3;
    }
#ifdef __CUDACC__
    if(c.gpu){
        auto direction=restore?cudaMemcpyHostToDevice:cudaMemcpyDeviceToHost;
        if(cudaMemcpy(restore?c.q:c.hq.data(),restore?c.hq.data():c.q,c.hq.size()*8,direction)!=cudaSuccess ||
           cudaMemcpy(restore?c.b:c.hb.data(),restore?c.hb.data():c.b,c.hb.size()*8,direction)!=cudaSuccess ||
           cudaMemcpy(restore?c.s:c.hs.data(),restore?c.hs.data():c.s,c.batches*sizeof(State),direction)!=cudaSuccess)return 5;
    }
#endif
    if(!restore){std::memcpy(q,c.hq.data(),c.hq.size()*8);std::memcpy(b,c.hb.data(),c.hb.size()*8);
        std::memcpy(state,c.hs.data(),c.batches*sizeof(State));}
    return 0;
}
void qecc_destroy(void *p){delete static_cast<Context*>(p);}
// SHAKE KAT endpoint used by local tests, not a separate evaluator.
void qecc_shake(const unsigned char *msg,size_t n,U *out,size_t words){
    Shake s;shake_init(s,msg,n);for(size_t i=0;i<words;++i)out[i]=draw(s);
}
}
#ifndef QECC_LIBRARY
int main(){
    U q[3]={0xaaaa,0xcccc,0},b[1]={0};State s={};s.base=NONE;
    shake_init(s.rng,reinterpret_cast<const unsigned char*>("test"),4);
    Op ops[]={{13,0,1,0,2,NONE,NONE,NONE},{12,0,NONE,NONE,2,0,NONE,NONE},
        {9,0,NONE,0,1,NONE,0,NONE}};
    apply(ops,3,q,b,s,1,0);
    if(s.phase||q[2]||s.tof!=64){std::cerr<<"FAIL\n";return 1;}
    std::cout<<"{\"core_self_test\":\"PASS\"}\n";
}
#endif
