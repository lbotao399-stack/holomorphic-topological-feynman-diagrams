#!/usr/bin/env python3
"""Exact positive recomposition after an independently checked new main."""
import argparse
from fractions import Fraction as F
p=argparse.ArgumentParser();p.add_argument('outwardMain');a=p.parse_args()
main=F(a.outwardMain)
orig=F('1.23926978416218')
assert 0<main<orig,'new directed main does not improve old one'
fixed=sum(map(F,['.02859991405618950','.03388437320351078','.00302209298225',
 '.000117568017020512','.000861444198764','18.75209428870560']))
support={
 'original direct ceilings, public terminal':list(map(F,['.036867173661350','.02940040403935940'])),
 'four-block cold direct refined ceilings':list(map(F,['.036842695096826677','.029307756671908778'])),
}
expected=[F('20.124117043026224192'),F('20.123999917094250247')]
D=10**18
print('main ceiling',main,'exact strict reduction',orig-main)
for label,z in zip(support,expected):
 others=sum(support[label])+fixed
 assert others+orig==z
 ans=others+main
 q=-((-ans.numerator*D)//ans.denominator)+1
 print(label,'exact',ans,'strict rounded upper',f'{q//D}.{q%D:018d}')
