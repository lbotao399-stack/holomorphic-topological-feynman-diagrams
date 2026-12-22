from fractions import Fraction as Q
p=Q(9,2); cl,ch=Q('1.2578167'),Q('1.2578214')
assert p*(p-1)==Q(63,4)
assert Q('24.918119')<p*(p-1)*cl*cl<p*(p-1)*ch*ch<Q('24.918307')
assert 4*p*p*(p-1)==Q(567,2)
assert p-2==Q(5,2)
print('PASS exact normalized Haar susceptibility constants')
