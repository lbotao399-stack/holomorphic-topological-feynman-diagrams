#!/usr/bin/env python3
"""Fuse independent same-k N352 positive spare strata before inverse NTT."""
from pathlib import Path
from hashlib import sha256
from sys import argv
p=Path(__file__).resolve().parent/'ht_mixed_K5_archive_spare_negative_split_mode0_20261221.cpp'
data=p.read_bytes()
assert sha256(data).hexdigest()=='42cf8189466d8903a925eef65f6021d8629df8a588e9b4c6d5cf92a283568f7d'
s=data.decode()
l=s.index(' auto contract=[&](int which,int mode)')
m=s.index(' unsigned g=powmod<P2>',l)
k=s.index('\n\nstd::printf("conditionalTerm=',m)
end=s.index(' I f=num(128)*rt(pi)*umass',k)
prep=s[l:m].replace(' auto contract=[&](int which,int mode){',''' constexpr int modesForSpare=4;
 std::array<std::vector<V>,modesForSpare> AA1,AA2,BB1,BB2;
 __uint128_t maxCRT=0;
 auto prep=[&](int which,int mode){''')
prep+=''' maxCRT+=(__uint128_t)sxmax*symax;
 AA1[which].assign(X1.begin(),X1.end());AA2[which].assign(X2.begin(),X2.end());
 BB1[which].assign(Y1.begin(),Y1.end());BB2[which].assign(Y2.begin(),Y2.end());
 std::printf("fused row preparation stratum=%d rowSums=%llu,%llu\\n",which,(unsigned long long)sxmax,(unsigned long long)symax);
 std::fflush(stdout);
 };
 for(int st=0;st<modesForSpare;st++)prep(st,0);
 if(maxCRT>=(__uint128_t)P1*P2)throw std::runtime_error("summed CRT mass wrap");
 NTT<P1> T1;NTT<P2>T2;
 const int mode=0;
'''
tail=s[m:k]
old='for(int k=0;k<M;k++){int mk=(M-k)%M;a[k]=(u64)X1[i][k]*Y1[j][mk]%P1;b[k]=(u64)X2[i][k]*Y2[j][mk]%P2;}'
new='''for(int k=0;k<M;k++){
    int mk=(M-k)%M;u64 v1=0,v2=0;
    for(int st=0;st<modesForSpare;st++){
      v1+=(u64)AA1[st][i][k]*BB1[st][j][mk]%P1;
      v2+=(u64)AA2[st][i][k]*BB2[st][j][mk]%P2;
    }
    a[k]=v1%P1;b[k]=v2%P2;
  }'''
assert tail.count(old)==1 and tail.count('if(C>sxmax*symax)')==1
tail=tail.replace(old,new).replace('if(C>sxmax*symax)','if(C>maxCRT)')
tail+=''' const double total0=total;
 std::printf("fused positive mode0 raw %.17g\\n",total0);
'''
Path(argv[1]).write_text(s[:l]+prep+tail+s[end:])
