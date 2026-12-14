// Independent support, frequency and distinct-node audit. No determinant grids.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <random>
#include <vector>
using namespace std;
#include "fastfield.hpp"

using u64=uint64_t;
using code=array<uint8_t,8>;

struct Enumerate {
    vector<vector<code>> groups;
    array<vector<pair<int,unsigned>>,9> tail;
    unsigned int order;
    int w[9];
    code powers{};
    void enumerate(int v, size_t slot, unsigned label, int edge) {
        if (v==9) {
            groups[label%order].push_back(powers);
            return;
        }
        if (slot==tail[v].size()) {
            if (v>=3 ? !(w[v]&1) : !w[v]) enumerate(v+1,0,label,edge);
            return;
        }
        auto [j,a]=tail[v][slot];
        const bool kept=(v>=3 || slot+1<tail[v].size());
        int last=min(w[v],w[j]);
        int first=kept?0:w[v];
        int step=1;
        if (v>=3 && slot+1==tail[v].size()) first=w[v]&1,step=2;
        for (int k=first;k<=last;k+=step) {
            w[v]-=k;
            w[j]-=k;
            if (kept) powers[edge/2]=(powers[edge/2]&(edge%2?15:240)) | (k<<(4*(edge%2)));
            enumerate(v,slot+1,label+a*k,edge+kept);
            w[v]+=k;
            w[j]+=k;
        }
    }
    void read(int n,int high) {
        order=n;
        groups.resize(order);
        for(auto &g:groups) g.reserve(high);
        for(int i=0,a,b;i<18;++i){
            cin>>a>>b;
            assert(a<b && b>=3);
            tail[a].emplace_back(b,0);
        }
        mt19937 seed(329);
        int d=0;
        for(int i=0;i<9;++i) {
            int k=0;
            for(auto &e:tail[i]) {
                if (i<3 && ++k==int(tail[i].size())) continue;
                e.second=seed()%order;
                ++d;
            }
            cin>>w[i];
        }
        assert(d==15);
        enumerate(0,0,0,0);
    }
    // Direct exponent accumulation modulo p-1 with a generation-stamped set.
    u64 unique_nodes(unsigned p,int trial) {
        mt19937 gen(p);
        unsigned b[16]={};
        for(int i=0;i<=trial;i++) for(int j=0;j<15;++j) b[j]=1+gen()%(p-2);
        u64 table[8][256];
        for(int i=0;i<8;++i) for(int k=0;k<256;++k)
            table[i][k]=(k%16)*u64(b[2*i])+(k/16)*u64(b[2*i+1]);
        constexpr unsigned size=16384;
        vector<unsigned> mark(size),key(size);
        u64 total=0;
        for(unsigned j=0;j<order;++j){
            assert(groups[j].size()<size);
            for (auto &e:groups[j]){
                u64 u=0;
                for(int k=0;k<8;++k) u+=table[k][e[k]];
                unsigned x=u%(p-1);
                unsigned t=(x*0x9e3779b9u)>>18;
                while(mark[t]==j+1){
                    assert(key[t]!=x);
                    t=(t+1)%size;
                }
                mark[t]=j+1;
                key[t]=x;
                total+=u64(x)*(j+1);
            }
        }
        return total;
    }
};

void field(unsigned p) {
    M=p;
    minus_inv=-F::reciprocal();
    mt19937 gen(p);
    for(int k=0;k<100;++k){
        int x[16],y[16],z[16];
        for(int i=0;i<16;i++) {
            x[i]=1+gen()%(p-1);
            y[i]=gen()%p;
        }
        x[k%16]=p-1;
        y[(k+1)%16]=0;
        auto a=F::load(x),b=F::load(y);
        (a*b+b-a).store(z);
        for(int i=0;i<16;i++)
            assert(u64(z[i])==(u64(x[i])*y[i]+y[i]+p-x[i])%p);
        (a.inverse()*b).store(z);
        for(int i=0;i<16;i++) assert(u64(z[i])*x[i]%p==u64(y[i]));
        bool ok=false;
        try{(void)b.inverse();}catch(retry&){ok=true;}
        assert(ok);
    }
}
int main(){
    unsigned primes[9];
    for(auto &p:primes) {cin>>p;field(p);}
    int id,n,high;
    while(cin>>id>>n>>high){
        Enumerate audit;
        audit.read(n,high);
        unsigned count=0,lo=-1,hi=0;
        u64 check=0;
        for(auto &v:audit.groups){
            unsigned k=v.size();
            count+=k;
            lo=min(lo,k);
            hi=max(hi,k);
        }
        for(auto p:primes){
            int trial;
            cin>>trial;
            check+=audit.unique_nodes(p,trial);
        }
        cout<<id<<' '<<count<<' '<<lo<<' '<<hi<<' '<<check<<endl;
    }
}
