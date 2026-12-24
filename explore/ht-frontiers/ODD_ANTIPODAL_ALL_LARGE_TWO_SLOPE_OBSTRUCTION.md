# All large odd counts: strict fifth-moment obstruction on balanced two-slope tunes

Use the established odd antipodal boundary-origin tree with exactly one direct exposed attachment (d=1). Let A be the total inactive Dirichlet shape, and assume A≥7. The two inactive slopes are grouped at M and −N with M,N>0 and arbitrary positive group shapes summing to A, chosen to balance E[V]=0. This note proves that the exact normalized signed coefficient K₅ is strictly negative at every K₃ tune in this two-slope class, uniformly as an algebraic result for all real A≥7. It extends the [former A=7/N15 calculation](FIFTEEN_TERMINAL_ALL_BALANCED_TWO_GROUPS_NO_GO.md), but makes no assertion for three or more distinct inactive slopes.

## Beta reduction and the tune

As before U=a+bV with a=E[U], b=(√(1+M²)−√(1+N²))/(M+N), J=1−b². Put P=MN and D=M−N; then D=2ab/J and a²=1+JP. The shifted-Beta integration by parts gives (A+n)μ_(n+1)=n(Pμ_(n−1)+Dμ_n) for μ_n=E[V^n], μ₀=1, μ₁=0. The cubic coefficient is
K₃=a/(A+1)+a(1−2b)μ₂−c μ₃, c=b²−b+1/2.
It is strictly positive for b≤0 since μ₃ has the sign of b. At a tune, solving the equation gives
G=(2b−1)(A+2)J+4bc,
P=(A+2)J/G, a²=(G+(A+2)J²)/G, G>0.
For 0≤b≤2/5, G is at most its A=7 value, since (2b−1)J is nonpositive. That value is −9+20b+5b²−14b³, increasing on this interval and still negative at 2/5. Thus any tune has 2/5<b<1.

## Fifth coefficient and exact bivariate numerator

The finite angular K_n formula gives
K₅=E[−VU⁴+2V²U³−3V³U²+(3/2)V⁴U−(3/8)V⁵]
 + E[2U³−9VU²+9V²U−(15/4)V³]/(A+3)
 + 9E[U]/[2(A+1)(A+3)].
This uses E[V]=0. The normalized two radial ratios at degree five are 1/(A+3) and 3/[(A+1)(A+3)]. To replay, expand U=a+bV, use the shifted-Beta recurrence through μ₅ and the cubic tuning equation to combine the first two μ₂,μ₃ terms. The following factorized numerator provides an independent short integer expansion recipe:
Define B=A+2, C=G+B J², H=B²J³+8Cb²,
c₂=1−2b+2b², c₄=3−12b+12b²−8b³, c₅=−3+12b−24b²+16b³−8b⁴,
R₂=9−18b+6b², R₃=−15+36b−36b²+8b³.
Set
N = −64 c₂ b C (A+3)(A+4) J²
    −32 C (A+4) G J²
    +12 c₄ (A+4) J H
    +16 c₅ B b (A+3) J³
    +24 c₅ b H
    +8 R₂ B (A+4) G J³
    +8 R₃ b (A+4) G J²
    +36(A+4) G² J².
Then K₅/a = N/[8(A+1)(A+3)(A+4)G²J²]. For example μ₂=BJ/[(A+1)G], μ₃/a=4b/[(A+1)G], μ₄=3H/[(A+1)(A+3)G²J], and μ₅/a=4[(P μ₃/a)+(2b/J)μ₄]/(A+4). These formulas and the cubic removal give the numerator without solving any nonlinear polynomial in A.

The integer polynomial N is divisible by b; set R_A(b)=−N/b. Substitute A=7+e and b=(2/5+t)/(1+t). Direct bivariate integer expansion gives the following ascending t coefficient rows of 5^10(1+t)^10 R_(7+e)((2/5+t)/(1+t)):
e^0: [204128107008,2351047241760,10787741474400,26793049086000,40410893790000,38933461800000,24447501000000,10034910000000,2641500000000,404250000000,26250000000].
e^1: [57605198112,659575995120,2974647726000,7162583436000,10272609540000,9134694000000,5045206500000,1685610000000,319950000000,27000000000,0].
e^2: [5390614656,61435382400,272409573600,635475654000,864118710000,702765000000,331996500000,82710000000,8550000000,0,0].
e^3: [166846176,1896758640,8275251600,18696960000,24046200000,17722800000,6912000000,1080000000,0,0,0].
Higher e rows are zero. To reproduce the table, expand the factorized N at A=7+e, drop the zero constant b column, negate and shift powers by one, then map each b^j row to (2+5t)^j [5(1+t)]^(10−j). All arithmetic is integer; the e⁰ row also equals sixteen times the earlier A=7 univariate transformed certificate.

Every coefficient is nonnegative, with e⁰ row strictly positive. Hence R_A(b)>0 on the entire tuned range A≥7, 2/5<b<1. The denominator, a and b are positive, and N=−b R_A(b)<0, proving K₅<0.

## Scope

For the physical d=1 odd family A=k with N=2k+1. If k is odd and k≥7, a leading log would require K₁=K₃=K₅=0 among its lower odd jets; this theorem rules it out on every grouped two-slope law. For even k the [previously proved half-integral leading-density obstruction](ODD_ANTIPODAL_LEADING_LOG_MOMENT_CRITERION.md) is already enough. Local sufficiently small distinct splittings about any given two-group tune retain the strict fifth sign by continuity when lower conditions are retuned. The result does not rule out genuine many-slope configurations, and no rank claim follows.

## Independent exact bivariate check

```python
import sympy as s
from math import comb
b,a,t,e,A=s.symbols('b a t e A')
J=1-b*b;c=b*b-b+s.Rational(1,2);B=A+2
G=(2*b-1)*B*J+4*b*c;C=G+B*J**2;H=B**2*J**3+8*C*b*b
c2=1-2*b+2*b*b;c4=3-12*b+12*b*b-8*b**3
c5=-3+12*b-24*b*b+16*b**3-8*b**4
R2=9-18*b+6*b*b;R3=-15+36*b-36*b*b+8*b**3
num=-64*c2*b*C*(A+3)*(A+4)*J**2-32*C*(A+4)*G*J**2+12*c4*(A+4)*J*H+16*c5*B*b*(A+3)*J**3+24*c5*b*H+8*R2*B*(A+4)*G*J**3+8*R3*b*(A+4)*G*J**2+36*(A+4)*G**2*J**2

P=B*J/G
M2=P/(A+1); M3=4*b/((A+1)*G)
M4=3*H/((A+1)*(A+3)*G**2*J)
M5=4*(P*M3+2*b*M4/J)/(A+4)
m=[1,0,M2,M3,M4,M5]
den=8*(A+1)*(A+3)*(A+4)*G**2*J**2
form=[(4,1,-1),(3,2,2),(2,3,-3),(1,4,s.Rational(3,2)),(0,5,-s.Rational(3,8)),(3,0,2/(A+3)),(2,1,-9/(A+3)),(1,2,9/(A+3)),(0,3,-s.Rational(15,4)/(A+3)),(1,0,9/(2*(A+1)*(A+3)))]
def factor_dict(sc):
 z=s.factor(sc); c,facs=z.as_coeff_mul(); return c,list(facs)
term=[]
for i,k,c in form:
 for q in range(i+1):
  n=k+q
  if n==1: continue
  h=i-q+(n%2)-1;assert h>=0 and h%2==0
  term.append(s.cancel(den*s.sympify(c)*comb(i,q)*b**q*(C/G)**(h//2)*m[n]))
assert s.expand(sum(term)-num)==0
Q=s.Poly(s.expand(num.subs(A,7+e)),b);assert Q.nth(0)==0 and Q.degree()==11
trans=s.Poly(s.expand(-sum(Q.nth(j+1)*(2+5*t)**j*(5*(1+t))**(10-j) for j in range(11))),e,t)
assert trans.degree_list()==(3,10)
assert all(trans.nth(0,j)>0 for j in range(11))
assert all(v>=0 for v in trans.coeffs())
for i in range(4): print([trans.nth(i,j) for j in range(11)])
print('PASS exact all-A two-slope moment reduction and positive bivariate rows')
```
