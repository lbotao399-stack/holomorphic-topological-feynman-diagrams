"""Quantitative separation using the same complete direct36 coefficient guards."""
from fractions import Fraction as F
from pathlib import Path
import contextlib,io,runpy,sys
d=Path(__file__).resolve().parent
assert __debug__
sys.argv=[str(d/'ratio.py'),'1/1000000000']
with contextlib.redirect_stdout(io.StringIO()):
 R=runpy.run_path(sys.argv[0])
sys.argv=[str(d/'convex.py'),'1/1000000000']
with contextlib.redirect_stdout(io.StringIO()):
 C=runpy.run_path(sys.argv[0])
m,M=C['jlo'],C['jhi']
assert F(41,50)<m<=M<29
T=(F(0),F(1,160))
# Use the same high chart but sharpen t to the convexity counts.
bbox=R['tb']
# tb has T default already 1/64; explicit extra t box.
Mt,My,Mth,Mty,Mhy,Mhh=(F(max(abs(x) for x in bbox(k,T0=T)).__ceil__()) for k in (
 (1,0,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1),(0,2,0)))
dH=F((-bbox((0,1,0),T0=T)[1]).__floor__())
assert dH>0
Lt=Mt/dH;Ly=My/dH
MtyLower=(Mty+Mth*Ly+Mhy*Lt)/dH
MtyAbs=MtyLower+Mhh*Lt*Ly/dH
L=1+Ly+T[1]*MtyAbs; l=1-T[1]*MtyLower
print('root curvature interval',float(m),float(M))
print('secant derivative magnitude',str(l),str(L),float(l),float(L))
assert F(5,6)<l<=L<F(5,3) and Ly<F(1,6)
zlo,zhi=C['zlo'],C['zhi'];eta=C['eta']
assert (zlo-eta)**2>13 and zhi**2<15
# y derivative of the first raw asymptotic offset a1(y), preserving its sign.
D0=R['bounds'](R['dd']((0,1,0)),(0,0),(zlo,zhi),(0,0))
D2=R['bounds'](R['dd']((0,2,0)),(0,0),(zlo,zhi),(0,0))
assert D0[1]<0 and D2[1]<0
a1L=zhi*max(map(abs,D2))/(6*(-D0[1]))
assert a1L<F(11,2)
print('first offset derivative abs',float(a1L))
# Raw common source shift bounds (t+u)/3 < Xi-A < 16(t+u) safely.
assert F(29,2)*(1+F(11,640))<15
print('PASS explicit positive separation of neighboring reciprocal secants and common sources')
