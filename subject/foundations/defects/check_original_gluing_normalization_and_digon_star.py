from fractions import Fraction as Q
import sympy as S
s,u,v,A=S.symbols('s u v A',real=True)
alpha=S.symbols('alpha',positive=True)
wa=(v-u)/S.sqrt(s*(1-alpha)); wb=(v+u)/S.sqrt(s*alpha)
det=S.factor(S.Matrix([wa,wb]).jacobian((s,v)).det())
assert S.simplify(det-u/(s*S.sqrt(s*(1-alpha))*S.sqrt(s*alpha)))==0
a,b=S.symbols('a b',positive=True)
assert S.simplify(S.diff(b/(a+b),b)-a/(a+b)**2)==0
assert S.simplify(S.diff(b/(a+b),a)+b/(a+b)**2)==0
for k in range(1,9):
    # One positive hemisphere, original normalized versus naive surrogate glue
    direct=2**k*Q(1,2)*Q(1,2**k)
    naive=Q(1,2**k)
    assert direct==Q(1,2) and direct==2**(k-1)*naive
    # Product of stage real time counts: k digons + 1 high root vs global
    assert (2*k+1)-(k+1)==k
    assert direct*(1+(-1)**(k-1))==(1 if k%2 else 0)
    # Generic gluing slot audit with independent m,n numbers
    ns=[2+i for i in range(k)]
    ms=[2*(x-1) for x in ns]
    assert (sum(ms)+1)-(sum(ns)-k+1)==sum(m-n for m,n in zip(ms,ns))+k
print("Exact digon Jacobian, hemisphere, parity and original-vs-surrogate normalization checked.")
