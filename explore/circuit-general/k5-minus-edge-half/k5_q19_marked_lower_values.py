#!/usr/bin/env python3
"""Exact direct lower periods used by the marked q19 pilot."""
from fractions import Fraction as F
from k5_q15_geometry import INC,converges
from k5_nonpositive_deficit_examples import calculate
expected={
    "1178836638": (F(10200136211,26450539315200),-F(122865806181,3144603255439360)),
    "1268872458": (F(288104345,145747869696),-F(77295563471,385928581349376)),
    "1268872368": (F(10793415571,25190989824000),-F(37231240487,857619069665280)),
    "1268872278": (F(390426599,714164561510400),-F(1937573,35734127902720))
}
for label,q in expected.items():
    a=tuple(map(int,label));n=17
    assert converges(a,n)
    ds=tuple(sum(a[i] for i in S)-n for S in INC)
    assert min(ds)==0 and ds[0]==0
    got=calculate(a,1,0,0,n)
    assert got==q
    print("q17 lower period",label,got)
