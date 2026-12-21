#!/usr/bin/env python3
"""Generate exact four-strata same-mask N352 mode-zero archive contraction."""
from pathlib import Path
from hashlib import sha256
from sys import argv
p=Path(__file__).resolve().parent/'ht_mixed_K5_archive_exact_spare_complement_20261221.cpp'
a=p.read_bytes()
assert sha256(a).hexdigest()=='2706f379772b852a3c0d72fef62903bb513c6667aa5970441b15521c785d4439'
s=a.decode()
subs=[
 ('array<std::vector<double>,6> Fxc,Fyc; for(int i=0;i<6;i++)','array<std::vector<double>,8> Fxc,Fyc; for(int i=0;i<8;i++)',1),
 ('array<std::array<double,HT>,3> Wp,Wm','array<std::array<double,HT>,4> Wp,Wm',1),
 ('double cp[3]={0.,0.,0.},cm[3]={0.,0.,0.};','double cp[4]={},cm[4]={};',1),
 ('const int ls=orient?2:(k<HP/2?0:1);','const int ls=(orient?2:0)+(k<HP/2?0:1);',1),
 ('for(int ls=0;ls<3;ls++)','for(int ls=0;ls<4;ls++)',3),
 ('const double Mx=ls==2?.5:.25;','const double Mx=.25;',1),
 ('double ax[6]={0.,0.,0.,0.,0.,0.},ay[6]={0.,0.,0.,0.,0.,0.};','double ax[8]={},ay[8]={};',1),
 ('for(int sign=0;sign<6;sign++)','for(int sign=0;sign<8;sign++)',1),
 ('{inv(pz),v,r,wp,2});','{inv(pz),v,r,wp,2+positive});',1),
 ('{inv(pz),inv(v),r,wm,2});','{inv(pz),inv(v),r,wm,2+positive});',1),
 ('const size_t FK=2*KS*KV*6;','const size_t FK=2*KS*KV*8;',1),
 ('for(int a=0;a<6;a++){const int k=(i*KV+j)*6+a;FERx[k]=FERy[k]=FERxc[k]=FERyc[k]=(u0mass*num(a>=4?.5:.25)).h;}','for(int a=0;a<8;a++){const int k=(i*KV+j)*8+a;FERx[k]=FERy[k]=FERxc[k]=FERyc[k]=(u0mass*num(.25)).h;}',1),
 ('double ax[3]={0.,0.,0.},ay[3]={0.,0.,0.},','double ax[4]={},ay[4]={},',1),
 ('xc[3]={0.,0.,0.},yc[3]={0.,0.,0.};','xc[4]={},yc[4]={};',1),
 ('const int k=(i*KV+j)*6+2*ls+sg;','const int k=(i*KV+j)*8+2*ls+sg;',1),
 ('int f=(ii*KV+jj)*6+sign;','int f=(ii*KV+jj)*8+sign;',1),
 ('const double total0=U(U(contract(0,0)+contract(1,0))+contract(2,0));\n const double total1=U(U(contract(0,1)+contract(1,1))+contract(2,1));\n const double total=U(total0+total1);',
  'const double a0=contract(0,0),a1=contract(1,0),a2=contract(2,0),a3=contract(3,0);\n const double total0=U(U(U(a0+a1)+a2)+a3);\n const double total1=0.,total=total0;\n std::printf("exact positive mode0 contraction parts %.17g %.17g %.17g %.17g\\n",a0,a1,a2,a3);',1),
]
for old,new,count in subs:
 assert s.count(old)==count,(old,s.count(old),count)
 s=s.replace(old,new)
# The staged compact runner intentionally does not claim the legacy internal upper
# printed with obsolete rim and inactive higher modes. Only directed main is emitted.
old='std::printf("conditionalTerm=%d rowSums=%llu,%llu\\n",which,(unsigned long long)sxmax,(unsigned long long)symax);return total;'
new='std::printf("conditionalTerm=%d rowSums=%llu,%llu rawPartial=%.17g\\n",which,(unsigned long long)sxmax,(unsigned long long)symax,total);std::fflush(stdout);return total;'
assert s.count(old)==1
s=s.replace(old,new)
pos=s.index(' std::printf("compact main=')
s=s[:pos]+''' const double prefmain=(num(128)*rt(pi)*lip*num(total0)/num((double)SCALE*SCALE)).h;
 std::printf("mode0 main only %.17g\\n",prefmain);
 return 0;
}
'''
Path(argv[1]).write_text(s)
