# A finite rational connection certificate in the distinct-pin source/displacement corner

This is the same double-scaled physical continued cut as in the [coalescent certificate](MIXED_FOUR_TERMINAL_COALESCENT_SOURCE_DISPLACEMENT_CORNER.md), but without coalescing any pins: (a,b,c)=(1,2,3). It gives a second exact cross-chart test with genuinely nonconstant elliptic angular weight. It does not reduce the order of the physical amplitude at fixed nonzero source.

Let x=β/r, h=−r², and change the outer angular variable to w=3−θ, so 2≤w≤3. The exact limiting jump from the exterior chart, after dividing its value at x=0, is
Y(q) = ∫₂³ g(w) Y_coal(q w²) dw / ∫₂³ g(w) dw,   q=x²/16,
with g(w)=w^(3/2) √[(6−w)(3−w)/(w−2)] and Y_coal deﬁned by the previous normalized hypergeometric series. This follows immediately by using w rather than θ in the exact limit: the factor a+a²T becomes (6−w)/2; the remaining θ factors give the displayed g up to a constant that cancels. In particular the value used to normalize is nonzero. Euler differentiation under the integral and series expansion are justified by uniform convergence on compact q sets and integrable endpoint square roots.

## Three-moment transfer and exact scalar certificate

Set m_k=∫₂³ w^k g(w)dw for k≥0. Use P=w(w−2)(3−w)(6−w); then g=w√P/(w−2). The derivative of w^k P g vanishes upon integration because this primitive is O(√(w−2)) at 2 and O((3−w)^(3/2)) at 3. It follows that
(k+6)m_{k+3}−(11k+103/2)m_{k+2}+(36k+126)m_{k+1}−(36k+90)m_k=0.
All stages can consequently be represented over Q(n) by the following three-dimensional discrete transfer. With column state u_n=(m_{2n},m_{2n+1},m_{2n+2}), u_{n+1}=T(2n+1)T(2n)u_n, where
T(k) has rows (0,1,0), (0,0,1), and ((36k+90)/(k+6),−(36k+126)/(k+6),(11k+103/2)/(k+6)).
Write Y(q)=∑ a_n q^n. Let b_n be the exact coalescent coefficients with b_0=1 and ratio
R(n)=(n+2)(n+5/2)/[(n+1)(n+3/2)(n+5/4)(n+7/4)].
Then a_n=b_n m_{2n}/m_0. In particular w∈(2,3) gives 4< a_1/b_1 <9, and the state has no numerical-fit inputs. Its first two remaining initial values are the exact integrals m_1/m_0 and m_2/m_0. This supplies a compact finite recurrence even at source/displacement position q=0, where the differential equation is singular.

Here is an explicit scalar eliminator formula, requiring only matrix multiplication and polynomial GCD. Define M(n)=R(n)T(2n+1)T(2n), r_0=(1,0,0), r_j(n)=r_{j-1}(n+1) M(n), and let p_j(n)=(-1)^j times the determinant of the 3×3 matrix obtained from (r_0;r_1;r_2;r_3) by deleting row j, multiplied by a common denominator and divided by the polynomial content. With D=q∂q the exact scalar operator is
L = D(D−1)(D−2) ∑_{j=0}^3 q^(3−j) p_j(D−j).
Indeed the finite row identity gives ∑ p_j(n) a_{n+j}=0, while the discrepancy in the first three Taylor coefficients from the shift convention is a polynomial of degree at most two, annihilated by the left factor. L is nonzero: at n=0, r_0,r_1,r_2 are independent, so p_3 is not the zero polynomial and different q powers cannot cancel. This is a constructive bound/certificate, not a minimal differential order claim.

## Symbolic replay

```python
import sympy as s
n,k,w=s.symbols('n k w')
P=w*(w-2)*(3-w)*(6-w)
U=k*P/w+s.Rational(3,2)*s.diff(P,w)+P/w-P/(w-2)
assert s.cancel(U-((k+6)*w**3-(11*k+s.Rational(103,2))*w**2+(36*k+126)*w-(36*k+90)))==0
def T(k):
    return s.Matrix([[0,1,0],[0,0,1],[(36*k+90)/(k+6),-(36*k+126)/(k+6),(11*k+s.Rational(103,2))/(k+6)]])
R=(n+2)*(n+s.Rational(5,2))/((n+1)*(n+s.Rational(3,2))*(n+s.Rational(5,4))*(n+s.Rational(7,4)))
M=R*T(2*n+1)*T(2*n)
rows=[s.Matrix([[1,0,0]])]
for j in range(3):
    rows.append((rows[-1].subs(n,n+1)*M).applyfunc(s.cancel))
B=s.Matrix.vstack(*rows[:3])
assert B.subs(n,0).det()!=0
p=[s.cancel((-1)**j*s.Matrix.vstack(*(rows[k] for k in range(4) if k!=j)).det()) for j in range(4)]
den=s.lcm([s.denom(x) for x in p])
p=[s.cancel(x*den) for x in p]
cont=s.gcd_list(p)
p=[s.cancel(x/cont) for x in p]
assert all(s.Poly(x,n).is_univariate for x in p)
assert (sum((p[j]*rows[j] for j in range(4)),s.zeros(1,3))).applyfunc(s.cancel)==s.zeros(1,3)
print('operator coefficient degrees', [s.degree(x,n) for x in p])
```

Transfer reduction is outside the original rational h coordinate frame. The relation to the universal physical connection uses the exact scaled physical period, not evaluation of its potentially singular matrix entries at h=β=0. There is no uncut claim.
