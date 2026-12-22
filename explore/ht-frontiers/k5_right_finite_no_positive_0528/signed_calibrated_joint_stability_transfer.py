from fractions import Fraction as Q
for B,L,m,F in [('156.669','157','.006386','1.00049'),('152.206','153','.006574','1.00061')]:
 B,L,m,F=map(Q,(B,L,m,F))
 assert B*m<F
 d=Q(9,10**6)
 assert B*d<1 and B/(1-B*d)<L
assert Q(2)*10**14/(Q(1,20000)**2)<10**23
assert 9*10**23*Q(1,10**29)==Q(9,10**6)
print("PASS exact calibrated joint norm and explicit nonlinear inverse transfer")
