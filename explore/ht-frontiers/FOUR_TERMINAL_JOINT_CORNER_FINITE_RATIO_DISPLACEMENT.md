# Complementary finite-ratio transfer and signed phase displacement
This is a local phase result, not an atlas or global real-root census. Use ε=η−1/6>0, and r_ε the exponentially small positive zero of limiting J. If δ/(ε r_ε)→L∈[0,∞), the physical small-scale simple root exists uniquely in each fixed multiplicative window of r_ε and satisfies
log(δ ξ_phys/r_ε)/ε → −L/2.
Thus a nonzero finite thickness shifts this root to smaller phase relative to the limiting root, by order ε in logarithmic coordinates. This extends the [prior δ=o(ε r_ε) transfer](FOUR_TERMINAL_JOINT_CORNER_FINITE_DELTA_TRANSFER.md) and does not count other physical roots.

## Refined finite-scale comparison
Use r for scaled phase, p=δ/r, Iδ=πr δ^−3 G(r/δ), I=πr J. In the earlier exact wedge comparison, the first two polynomial-in-p corrections are
Iδ−I = C1(η)p + C2(η)p² + O(p³ + δ(1+log(1/r)) + poly(1/p)e^(−1/(2p))(1+log(1/r))),
C1=(2η+1)(6η−1)/4, C2=(2η+1)(6η−1)/16.
This holds for small p, 0<r≤1, η in a compact neighborhood of 1/6; one log derivative obeys the same remainder bound, with −N times each p^N displayed term. In particular neither first nor second correction has a nonzero coefficient at η=1/6.

Derivation on common wedge x≥1/2: write v=u+w, and expand s^j=[1−δw/(1−δu)]^j. The l-th w term has conditional integral (-1)^l j!/(j−l)! · (δ/r)^l times (1−δu)^−l after extending the upper w limit, whose omitted exponential tail is already controlled. The x weight adds (1−δu)^−3/2; its h-th Taylor term is (3/2+l)_h(δu)^h/h!. Let a_(j,n) be the coefficient of u^(j+n+1) in the n-th jet P_(j,n) after dividing U_j by δ^{j+3}. For N=n+l+h≥1, the u-moment for this highest power against w0=1/[√u(u+a)^(3/2)] has leading Γ(j+n+h) r^(−j−n−h). Multiplying gives coefficient
a_(j,n)·(-1)^l j!/(j−l)! · (3/2+l)_h/h! · Γ(j+n+h)
for p^N. Summing N=1,2 produces the stated C1,C2; exact pinned symbolic replay below checks both. Note the conditional s term is w=v−u, not v. For N≥1 the Gamma argument is always positive because l≤j.

Why the remainders are uniform: same exact degree bound as the previous transfer note, deg_u P_(j,n)≤j+n+1. Every lower u power, or replacement of w0 by u^−2 for u≥1 in a highest-power moment, costs O(r(1+log(1/r))) relative to p^N, hence O(δ(1+log(1/r))) for N≥1, with a matching bound after one log derivative. The angular denominator differs from w0 by relative O(δ) uniformly in u, affecting at most a logarithmic zeroth moment. For N=0 no approximation of w0 is made: that term is exactly the limiting I. All n+l+h≥3 terms and x-weight Taylor remainders are O(p³) by the degree bound and finitely many exponential moments (on x≥1/2); derivatives add only polynomial moment factors. The omitted x<1/2 region and truncations of the limiting wedge keep the earlier exponential bound (including the j=0 log term). This derives the expansion without a uniform extension to r=0.

## Displacement
On fixed multiplicative windows around r_ε, limiting log-slope is (4+o(1))ε and all errors are o(ε) when p=O(ε). Thus the old sign and simplicity proof applies and gives r_phys/r_ε→1. At r=r_ε itself, p/ε→L, and the refined formula gives Iδ-I=2L ε²+o(ε²), since C1=2ε+O(ε²), C2=O(ε) and δ is exponentially small. The physical log-slope on that window is (4+o(1))ε; the mean value theorem yields the signed displacement formula. As a coarser existence extension, the same estimate also gives relative convergence when p=o(ε^(1/3)) at r_ε; no displacement coefficient claimed on this broader scale.

## Exact coefficient replay
Use the pinned `scaled_u.json` input identified in the [joint-corner proof](FOUR_TERMINAL_JOINT_EQUAL_RATIO_LATE_TIME_CORNER.md). Independent exact replay matched both coefficients.
```python
import sympy as s,json,hashlib,sys
from pathlib import Path
x,z,k,d,u,E=s.symbols('x z k d u E')
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
target=[
 -(2*E+1)*(6*E**2+6*E*u+3*E-u)/2,
 (28*E**3+48*E**2*u+28*E**2+24*E*u**2+28*E*u+7*E+4*u**2+2*u)/2,
 -(2*E+2*u+1)*(-2*E**2+4*E*u-E+2*u**2+u)/2,
 -E*(2*E+2*u+1)**2/2
]
C=0
JJ=[]
for j,L in enumerate(json.loads(raw)):
 A=sum(s.Rational(n,den)*x**i*z**v*k**l for ((i,v,l),n,den) in L)
 P=s.Poly(A.subs({x:1-u*d,z:1-d,k:(1-E*d)/2}),d)
 assert min(i[0] for i in P.monoms())==j+3
 assert s.factor(P.nth(j+3)-target[j])==0
 aa=s.Poly(target[j],u).nth(j+1)
 cc=s.Poly(P.nth(j+4),u).nth(j+2)
 v=s.factor(s.factorial(j)*(cc+(s.Rational(3,2)-int(j>=1))*aa))
 C+=v
 JJ.append(P)
 print(j,'a,c,v',s.factor(aa),s.factor(cc),v)
assert s.factor(sum(target)-(-2*u**3+4*E*u**2+(2*E+1)*(6*E+1)*u+2*E*(2*E+1)**2))==0
print('PASS four corner jets and unit-phase combination')

print('total',s.factor(C),'critical',s.factor(C.subs(E,s.Rational(1,6))))

for N in (1,2):
 tot=0
 for j,P in enumerate(JJ):
  for n in range(N+1):
   a=s.Poly(P.nth(j+3+n),u).nth(j+n+1)
   for l in range(min(j,N-n)+1):
    h=N-n-l
    tot+=a*(-1)**l*s.factorial(j)/s.factorial(j-l)*s.rf(s.Rational(3,2)+l,h)/s.factorial(h)*s.factorial(j+n+h-1)
 assert s.factor(tot-(2*E+1)*(6*E-1)/(4 if N==1 else 16))==0
 print('N',N,s.factor(tot))
```
