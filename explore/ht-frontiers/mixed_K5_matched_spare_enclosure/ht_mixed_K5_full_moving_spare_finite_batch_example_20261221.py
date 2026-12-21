from fractions import Fraction as Q
from math import isqrt

G=10**42
def roots(n):
    k=isqrt(n.numerator*G*G//n.denominator)
    return Q(k,G),Q(k+1,G)
pi_l=Q("3.141592653589793")
pi_u=Q("3.141592653589794")
sqrt_l=roots(pi_l)[0]
sqrt_u=roots(pi_u)[1]
t=Q(1,3)
log_l=2*sum((t**(2*i+1)/(2*i+1) for i in range(16)),Q(0))
log_u=log_l+2*t**33/(33*(1-t*t))
h=Q(1,2**40)
tau=Q(1,2**42)
A_l=Q(".013468667152521155")
A_u=Q(".013575737059226562")
L_l=40*log_l
L_u=40*log_u
lin_l=8*pi_l*sqrt_l*A_l*h
lin_u=8*pi_u*sqrt_u*A_u*h
corr_l=4*h**3*L_l**2/(135*sqrt_u)
corr_u=4*h**3*L_u**2/(135*sqrt_l)
err=2**55*h**3*(1+L_u)
lo=lin_l-corr_u-err
hi=lin_u-corr_l+err
assert lo>2*tau
assert hi-lo<tau/32
assert err<Q(1,2**59)
S=10**37
def fl(n):
    return n.numerator*S//n.denominator
def ce(n):
    return -fl(-n)
print("h=2^-40; absolute target tau=2^-42")
print("physical moving spare outward:",fl(lo),ce(hi),f"/{S}")
print("cubic correction magnitude outward:",fl(corr_l),ce(corr_u),f"/{S}")
print("analytic error upper:",ce(err),f"/{S}")
print("spare interval width upper:",ce(hi-lo),f"/{S}")
print("tau:",fl(tau),ce(tau),f"/{S}")
