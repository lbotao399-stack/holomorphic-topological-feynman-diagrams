from fractions import Fraction as Q
H=(Q('.004884'),Q('.004886'))
M=(Q('.000882'),Q('.000884'))
B=(Q('1.0362'),Q('1.0374'))
T=(Q('.1271'),Q('.1273'))
alpha=(-T[1]/B[0],-T[0]/B[1])
amin,amax=Q('1.388'),Q('1.390')
assert amin*amin*B[1]<2<amax*amax*B[0]
fmin,fmax=B[0]*M[0]/H[1],B[1]*M[1]/H[0]
gmin,gmax=2*H[0]**2*amin/(3*B[1]**2*M[1]),2*H[1]**2*amax/(3*B[0]**2*M[0])
print('alpha',*[float(x) for x in alpha])
print('phase sqrt coefficient',float(amin),float(amax))
print('minus F_t',float(fmin),float(fmax))
print('gamma',float(gmin),float(gmax))
assert Q('0.02320')<gmin<gmax<Q('0.02337')

assert Q("2.404")**2*B[1]<6<Q("2.407")**2*B[0]
print("three-root side phase coefficient",2.404,2.407)

