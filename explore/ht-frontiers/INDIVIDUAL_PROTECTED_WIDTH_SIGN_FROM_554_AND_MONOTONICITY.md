# Signed individual (6,7) width: negativity from 554 and increasing amplitude from 686

Keep the actual signed protected A7 coefficient and fix all other source, gauge, and width inputs. For real raw held width $\theta$,
$$
 A_7(\theta)<0\quad(\theta\ge554),\qquad
 \partial_\theta A_7(\theta)>0\quad(\theta\ge686).
$$
No sign or monotonicity is asserted below the corresponding cutoff. These are sufficient cutoffs, not sharp thresholds. No new signed width grid or quadrature is needed.

## Checked inputs

Put $v=1000/\theta$, $F(v)=v^{-5/2}A_7(1000/v)$, and $G=(5/2)F+vF'$. The actual raw derivative is $-v^{7/2}G/1000$. The [center and derivative certificate](INDIVIDUAL_PROTECTED_WIDTH_CENTER_AND_INTERVAL.md) gives $F(1)\in(-2.910158408,-2.910091538)$ and $F'(1)\in(0.021187195,0.02146678)$ since $F'(1)=-B'(0)$. The [two-anchor bridge](INDIVIDUAL_PROTECTED_WIDTH_SIGN_FROM_625.md) independently verified $F(4/3)<-2.9030183926898$ using the directed $\theta=750$ receipt; it also identifies the signed $\theta=2000$ enclosure. The [signed bridge through 5000](INDIVIDUAL_PROTECTED_WIDTH_SIGN_THROUGH_5000.md) supplies the signed $\theta=5000$ enclosure. All these refer to the same actual signed fixed-source ray.

In the [all-layer signed curvature checker](INDIVIDUAL_PROTECTED_WIDTH_PRACTICAL_RIGHT_TAIL.md) extend the permitted cap in bound(h) to $h\le2$. At $h=8/5$, an independent cold replay compared the exact Fraction outputs and passed:
```python
M0, Mlog, _, _ = bound(F(8,5))
assert M0 + Mlog < F('16.173')
```

Since $v\ge1/2$, $\log(1/v)<1$ bounds the logarithmic curvature term. For $h>8/5$ only positive increasing powers of $h$ contribute to the growth of the envelope. Their increase is bounded coefficientwise by the difference of two coarser envelopes with the common rational sector caps in the [two-anchor bridge](INDIVIDUAL_PROTECTED_WIDTH_SIGN_FROM_625.md). In particular $|F''|<16.256$ on $[1/2,500/277]$, and $|F''|<16.173$ on $[1/2,8/5]$. The purely algebraic curvature check consumes saved exact coefficient layers, not the $\theta=750$ signed point array.

## Forward signed value and slope bounds

With $a=1,b=4/3,L=b-a,\alpha=7/5$, integration by parts gives the endpoint derivative identity
$$
 F'(b)=\alpha\,\frac{F(b)-F(a)}{L}+(1-\alpha)F'(a)
 + \int_0^L [1-\alpha(1-s/L)]F''(a+s)\,ds .
$$
The affine kernel has $L^1$ mass $L(\alpha/2-1+1/\alpha)$. This uses the lower signed center derivative in the term with negative coefficient $1-\alpha$; replacing it by the upper derivative would not give a valid bound. Combining the signed upper $\theta=750$ anchor with this derivative upper bound, the upper Taylor quadratic proves $F<-0.025$ to $v=500/277$. It gives the same strict raw upper bound on $[554,750]$. Join the preceding signed proof for $\theta\ge625$.

To bound the derivative on $\theta\in[686,1000]$, use the same identity on $[1,4/3]$ with curvature cap 16.173. Green's formula bounds $F$ from above by the maximum of the two endpoint upper bounds plus $ML^2/8$. A Lipschitz tent from the two upper bounds on $F'$ gives $F'\le(F'(a)_{\rm up}+F'(b)_{\rm up}+ML)/2$. On $v\in[4/3,500/343]$, use the upper Taylor value and slope from $b$. The resulting exact inequalities give $G<-0.023$ throughout $v\in[1,500/343]$, and hence $\partial_\theta A_7>0.000023$ on $\theta\in[686,1000]$. On $v\in[1/5,1/2]$ and $[1/2,1]$, the signed endpoint values and $|F''|<20$ suffice: Green's formula bounds the value and a secant with the curvature correction bounds $F'$ uniformly. The exact upper bounds on $G$ are $-4.8625$ and below $-0.52268$, respectively. Join the [public tail derivative bound](INDIVIDUAL_PROTECTED_WIDTH_PRACTICAL_RIGHT_TAIL.md) for $\theta\ge5000$.

## Exact scalar checks

The following scalar replay reads a JSON object with F43_upper from the signed $\theta=750$ directed receipt and assumes the separate exact cap assertion displayed above. It reads no raw coefficient arrays and uses no quadrature. The directed $\theta=750$ replay and guarded layer proof are linked above.

```python
#!/usr/bin/env python3
"""Exact scalar for author-audited rational C caps and signed anchors, no algebra or grid."""
from fractions import Fraction as F
from math import comb,factorial
import json,sys
caps=[('0.005','11'),('0.00054','0.107'),('0.000025','0.00049'),('0.00000059','0.0000094'),('4.9e-8','5.0e-7'),('4.5e-9','1.9e-8'),('2.6e-10','3.1e-10'),('1.4e-11','8.4e-13'),('2.8e-16','6.0e-17')]
caps=[tuple(map(F,c)) for c in caps]
# Rational audit of the extension; no θ1000 anchor needed.
t0=F(1,4);lam=F(1,200)
def exp_lower(z):return sum(F(z)**k/factorial(k) for k in range(61))
def envelope(h):
 assert exp_lower(4)>t0/lam+h and exp_lower(F(7,5))>4 and exp_lower(1)>2
 M=caps[0][0]*4+caps[0][1]*F(7,5)
 for m,(cn,co) in enumerate(caps[1:],1):
  n=max(0,3-m)
  inner=lam**(-m)/F(m*comb(8,m)) if m<=3 else h**(m-3)*lam**(-3)/168
  outer=h**m*F(4**(3-n)-1,3-n)
  M+=cn*inner+co*outer
 return 4*F(8,27)*M,4*F(8,27)*caps[0][0]


# This scalar assumes the independently audited exact h=8/5 sector packet
# verifies bound(8/5)[0]+bound(8/5)[1] < 16.173. Do not use a rounded log
# to establish this premise. Only h-dependent positive terms contribute
# to the growth, dominated by their existing common near/outer caps.
h=F(500,277)
majorant=F('16.173')+envelope(h)[0]-envelope(F(8,5))[0]
D=F('16.256');assert majorant<D
c_lo=F('-2.910158408');d_lo=F('.021187195')
e_up=F('-2.9030183926898')
r=json.load(sys.stdin);assert F(r['F43_upper'])<e_up
L=F(1,3);alpha=F(7,5)
b_slope=alpha*(e_up-c_lo)/L+(1-alpha)*d_lo+D*L*(alpha/2-1+1/alpha)
s=h-F(4,3)
P=e_up+s*b_slope+D*s*s/2
assert b_slope>0 and P<F('-.025')
print('PASS conditional on exact sector base <16.173: A7<-.025 on [554,750]',float(majorant),float(P))

# Signed derivative on [686,1000], using h=100/57 curvature enclosure already checked.
b=F(4,3); D1_hi=F('.02146678')
D=F('16.173') # [1,1000/686] subset of exact base interval [1/2,8/5]
Db=alpha*(e_up-c_lo)/L+(1-alpha)*d_lo+D*L*(alpha/2-1+1/alpha)
Dmax=(D1_hi+Db+D*(b-1))/2
Fmax=max(F('-2.910091538'),e_up)+D*(b-1)**2/8
Gleft=F(5,2)*Fmax+b*Dmax
v=F(1000,686); u=v-b
Fmax=e_up+Db*u+D*u*u/2
Dmax=Db+D*u
Gright=F(5,2)*Fmax+v*Dmax
assert Gleft<F('-.023') and Gright<F('-.023')
print('PASS A7 raw derivative >.000023 for [686,1000]',float(Gleft),float(Gright))

D=F(20)
M0,Mlog=envelope(F(8,5))
assert exp_lower(2)>5 and M0+2*Mlog<D
def anchor(k,raw_abs_lo,raw_abs_hi,Fabs_lo,Fabs_hi):
 assert F(raw_abs_lo)**2*k**5>F(Fabs_lo)**2
 assert F(raw_abs_hi)**2*k**5<F(Fabs_hi)**2
 return -F(Fabs_hi),-F(Fabs_lo)
F02=anchor(5,'.051644894675663','.053082557532466','2.88','2.97')
F05=anchor(2,'.516063613842','.516595900072','2.85','2.93')
F1=F('-2.910158408'),F('-2.910091538')
def derivative(a,b,Fa,Fb):
 L=b-a
 Dmax=(Fb[1]-Fa[0])/L+D*L/2
 Fmax=max(Fa[1],Fb[1])+D*L**2/8
 return F(5,2)*Fmax+b*max(0,Dmax)
vs=[derivative(F(1,5),F(1,2),F02,F05),derivative(F(1,2),F(1),F05,F1)]
assert max(vs)<F('-.52')
print('PASS actual raw derivative positive for [1000,5000]',list(map(float,vs)))
```
