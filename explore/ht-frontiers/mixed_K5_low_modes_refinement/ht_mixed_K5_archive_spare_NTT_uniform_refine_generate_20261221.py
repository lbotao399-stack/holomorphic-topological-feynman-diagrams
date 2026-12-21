#!/usr/bin/env python3
"""Exact equal dyadic spare ψ strata in both longitudinal signs."""
from pathlib import Path
from hashlib import sha256
from sys import argv
p=Path(__file__).resolve().parent/'ht_mixed_K5_archive_spare_NTT_fuse_20261221.cpp'
data=p.read_bytes()
assert sha256(data).hexdigest()=='df894ee080bf27b451ccb741538ea310ab61dd0ba0b0fe1bb1ccf3411783beb3'
s=data.decode()
K=int(argv[1])
assert K in (2,4,8) # bound memory and computational scope; K divides both exact angular grids
anchors=[
 ('constexpr int PC=184,LC=384,HT=256,HP=192;',
  f'constexpr int PC=184,LC=384,HT=256,HP=192, PS={K};\n static_assert(HP%PS==0);',1),
 ('std::array<std::vector<double>,8> Fxc,Fyc; for(int i=0;i<8;i++)','std::array<std::vector<double>,4*PS> Fxc,Fyc; for(int i=0;i<4*PS;i++)',1),
 ('std::array<std::array<double,HT>,4> Wp,Wm;','std::array<std::array<double,HT>,2*PS> Wp,Wm;',1),
 ('double cp[4]={},cm[4]={};','double cp[2*PS]={},cm[2*PS]={};',1),
 ('const int ls=(orient?2:0)+(k<HP/2?0:1);','const int ls=orient*PS+k*PS/HP;',1),
 ('for(int ls=0;ls<4;ls++)','for(int ls=0;ls<2*PS;ls++)',3),
 ('const double Mx=.25;','const double Mx=1./(2*PS);',1),
 ('double ax[8]={},ay[8]={};','double ax[4*PS]={},ay[4*PS]={};',1),
 ('for(int sign=0;sign<8;sign++)','for(int sign=0;sign<4*PS;sign++)',1),
 ('constexpr int KS=44, KV=40, US=64, UV=48;','constexpr int KS=44, KV=40, US=64, UV=48;\n static_assert(US%PS==0);',1),
 ('if(2*b.a<b.den&&2*b.b>b.den)throw std::runtime_error("nonaligned sign stratum");\n     const int positive=2*b.a<b.den?0:1;',
  'if(b.a*PS/b.den!=(b.b*PS-1)/b.den)throw std::runtime_error("nonaligned sign stratum");\n     const int positive=b.a*PS/b.den;',1),
 ('r,wp,2+positive','r,wp,PS+positive',1),
 ('r,wm,2+positive','r,wm,PS+positive',1),
 ('const size_t FK=2*KS*KV*8;','const size_t FK=2*KS*KV*(4*PS);',1),
 ('for(int a=0;a<8;a++){const int k=(i*KV+j)*8+a;FERx[k]=FERy[k]=FERxc[k]=FERyc[k]=(u0mass*num(.25)).h;}',
  'for(int a=0;a<4*PS;a++){const int k=(i*KV+j)*(4*PS)+a;FERx[k]=FERy[k]=FERxc[k]=FERyc[k]=(u0mass*num(1./(2*PS))).h;}',1),
 ('double ax[4]={},ay[4]={},','double ax[2*PS]={},ay[2*PS]={},',1),
 ('xc[4]={},yc[4]={};','xc[2*PS]={},yc[2*PS]={};',1),
 ('const int k=(i*KV+j)*8+2*ls+sg;','const int k=(i*KV+j)*(4*PS)+2*ls+sg;',1),
 ('int f=(ii*KV+jj)*8+sign;','int f=(ii*KV+jj)*(4*PS)+sign;',1),
 ('constexpr int modesForSpare=4;','constexpr int modesForSpare=2*PS;',1),
]
for old,new,n in anchors:
 assert s.count(old)==n,(old,s.count(old),n)
 s=s.replace(old,new)
Path(argv[2]).write_text(s)
