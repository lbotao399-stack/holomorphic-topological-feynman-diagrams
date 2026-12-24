from fractions import Fraction as Q
q=Q
cl,ch=q('1.2578167'),q('1.2578214')
Cl,Ch=q('7.0012e-7'),q('7.0013e-7')
assert q('1.96539e-6')**2<Cl*Cl*cl**9
assert Ch*Ch*ch**9<q('1.96547e-6')**2
p=q(9,2)
assert p*(p-1)==q(63,4)
assert q('3.48913e-5')<2*Cl*p*(p-1)*cl*cl
assert 2*Ch*p*(p-1)*ch*ch<q('3.48922e-5')
fall=Q(1)
for j in range(5):fall*=p-j
assert fall==q(945,32)
print('PASS crossover shape-axis and susceptibility constants')
