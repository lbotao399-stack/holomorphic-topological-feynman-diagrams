#!/usr/bin/env python3
"""Fused same-mask eight ψ classes, each split by exact θ=π/4."""
from pathlib import Path
from hashlib import sha256
from sys import argv
p=Path(__file__).resolve().parent/'ht_mixed_K5_archive_spare_NTT_uniform_refine8_20261221.cpp'
a=p.read_bytes()
assert sha256(a).hexdigest()=='f92a20b992bdb649beb33625716bd594c317418c09d4bd2cb3fcedcdbb04dfad'
s=a.decode()
pairs=[
 ('array<std::vector<double>,4*PS> Fxc,Fyc; for(int i=0;i<4*PS;i++)','array<std::vector<double>,8*PS> Fxc,Fyc; for(int i=0;i<8*PS;i++)',1),
 ('array<std::array<double,HT>,2*PS> Wp,Wm;','array<std::array<double,HT>,4*PS> Wp,Wm;',1),
 ('double cp[2*PS]={},cm[2*PS]={};','double cp[4*PS]={},cm[4*PS]={};',1),
 ('const int ls=orient*PS+k*PS/HP;','const int ls=(j>=HT/2?2*PS:0)+orient*PS+k*PS/HP;',1),
 ('for(int ls=0;ls<2*PS;ls++)','for(int ls=0;ls<4*PS;ls++)',3),
 ('double ax[4*PS]={},ay[4*PS]={};','double ax[8*PS]={},ay[8*PS]={};',1),
 ('for(int sign=0;sign<4*PS;sign++)','for(int sign=0;sign<8*PS;sign++)',1),
 ('const int positive=b.a*PS/b.den;',
  'if(a.a*2/a.den!=(a.b*2-1)/a.den)throw std::runtime_error("nonaligned transverse stratum");\n     const int positive=b.a*PS/b.den+2*PS*(a.a*2/a.den);',1),
 ('const size_t FK=2*KS*KV*(4*PS);','const size_t FK=2*KS*KV*(8*PS);',1),
 ('for(int a=0;a<4*PS;a++){const int k=(i*KV+j)*(4*PS)+a;FERx[k]=FERy[k]=FERxc[k]=FERyc[k]=(u0mass*num(1./(2*PS))).h;}',
  'for(int a=0;a<8*PS;a++){const int k=(i*KV+j)*8*PS+a;FERx[k]=FERy[k]=FERxc[k]=FERyc[k]=(num(uThetaUpper[a/(4*PS)])*num(1./(2*PS))).h;}',1),
 ('double ax[2*PS]={},ay[2*PS]={},','double ax[4*PS]={},ay[4*PS]={},',1),
 ('xc[2*PS]={},yc[2*PS]={};','xc[4*PS]={},yc[4*PS]={};',1),
 ('const int k=(i*KV+j)*8+2*ls+sg;','const int k=(i*KV+j)*(8*PS)+2*ls+sg;',0),
 ('const int k=(i*KV+j)*(4*PS)+2*ls+sg;','const int k=(i*KV+j)*(8*PS)+2*ls+sg;',1),
 ('int f=(ii*KV+jj)*(4*PS)+sign;','int f=(ii*KV+jj)*(8*PS)+sign;',1),
 ('constexpr int modesForSpare=2*PS;','constexpr int modesForSpare=4*PS;',1),
]
for old,new,n in pairs:
 assert s.count(old)==n,(old,s.count(old),n)
 s=s.replace(old,new)
tag=' auto gap=[]'
assert s.count(tag)==1
s=s.replace(tag,''' std::array<double,2> uThetaUpper={};
 for(int j=0;j<HT;j++)uThetaUpper[j>=HT/2]=U(uThetaUpper[j>=HT/2]+wT[j]);
'''+tag)
Path(argv[1]).write_text(s)
