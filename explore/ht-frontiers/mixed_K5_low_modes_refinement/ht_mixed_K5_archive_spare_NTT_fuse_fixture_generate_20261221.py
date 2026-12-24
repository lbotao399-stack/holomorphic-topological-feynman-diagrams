#!/usr/bin/env python3
from pathlib import Path
from hashlib import sha256
from sys import argv
p=Path(__file__).resolve().parent/'ht_mixed_K5_archive_spare_negative_split_mode0_20261221.cpp'
raw=p.read_bytes()
assert sha256(raw).hexdigest()=='42cf8189466d8903a925eef65f6021d8629df8a588e9b4c6d5cf92a283568f7d'
h=raw.decode().split('int main(int argc,char**argv)')[0]
h+='#include <random>\n#include <cassert>\n'
h+=r'''
u64 crt(unsigned a,unsigned b){
 const unsigned g=powmod<P2>(P1,P2-2);
 return P1*(u64)((u64)((b+P2-a)%P2)*g%P2)+a;
}
int main(){
 constexpr int n=4;
 std::mt19937 pr(20261221u);
 NTT<P1> T1; NTT<P2> T2;
 for(int trial=0;trial<6;trial++){
   std::array<std::array<unsigned,M>,n> x={},y={};
   __uint128_t maxwrap=0;
   for(int st=0;st<n;st++){
     u64 sx=0,sy=0;
     for(int k=0;k<M;k++){
       x[st][k]=(pr()%4)?0:pr()%1500000;
       y[st][k]=(pr()%5)?0:pr()%1000000;
       sx+=x[st][k];sy+=y[st][k];
     }
     maxwrap+=(__uint128_t)sx*sy;
   }
   assert(maxwrap<P1*(u64)P2);
   std::array<unsigned,M> af={},bf={};
   std::array<u64,M> expected={};
   for(int st=0;st<n;st++){
     V a=x[st],b=y[st],c=x[st],d=y[st];
     T1.run(a,false);T1.run(b,false);T2.run(c,false);T2.run(d,false);
     for(int k=0;k<M;k++){
       const int kk=(M-k)%M;
       a[k]=(u64)a[k]*b[kk]%P1;c[k]=(u64)c[k]*d[kk]%P2;
       af[k]=(af[k]+a[k])%P1;bf[k]=(bf[k]+c[k])%P2;
     }
     T1.run(a,true);T2.run(c,true);
     for(int m=0;m<M;m++){
       u64 manual=0;
       for(int k=0;k<M;k++)manual+=(u64)x[st][(k+m)%M]*y[st][k];
       assert(crt(a[m],c[m])==manual);
       expected[m]+=manual;
     }
   }
   T1.run(af,true);T2.run(bf,true);
   for(int m=0;m<M;m++)assert(crt(af[m],bf[m])==expected[m]);
 }
 std::puts("exact positive CRT totals match manual sums on 6x1024 fused outputs and four separate terms each");
}
'''
Path(argv[1]).write_text(h)
