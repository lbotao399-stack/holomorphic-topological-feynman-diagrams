# No-gap eventually at both ends of every nonresonant unimodular fan

Fix any nonresonant primitive reciprocal vector k. In the fixed source convention write n=a·k,j=b_source·k; assume n j≠0 and n≠±j. Choose any reciprocal vector l₀ independent of k with det(k,l₀)=±1 and let l range over l₀+sk, s∈Z. In the normalized reciprocal basis (k,l), allow all cosines −1/2<t<1/2; exactly these two reciprocal pairs are then shortest. For all sufficiently large |s|, their complete first physical action is the shortest geometric action. The assertion is uniform in t for each fixed k and fan, including every zero of the leading signed prefactor, but is not uniform in k and does not include triple endpoint sums.

## Algebraic proof

Use second-vector source labels N,J, and δ=nJ−jN=±1 (fixed along the fan). Since n≠0, reparameterize by z=N/n; then N=zn, J=zj+δ/n, and z=s+N₀/n. Apply the normalized cosine formulas from the [general two-pair note](torus_general_two_pair_bounded_coefficient_scan.md). Let F_Σ and G_Σ denote the exact cleared numerators used there, namely the sums over the two oriented frames with common e²E² or e⁴E⁴, e=n−j and E=N−J. They have degrees in z at most 4 and 8. Their exact leading coefficients are
```
[z⁴] F_Σ = (j−n)³[−δ(9j+15n)+52 n(n²−j²)t(1−t²)]/δ,
[z⁸] G_Σ = 72 (j−n)⁷(3j+5n),
[z⁷] G_Σ = −288 (j−n)⁶[−6δj−8δn+(3j²n+2jn²−5n³)t]/n.
```
The normalization does not assume a circular spectrum interpolation: all coefficients are exact endpoint rational functions of the original integer labels, substituted only afterward. The rational z parameter therefore tracks the actual arithmetic progression.

If 3j+5n≠0, the z⁸ coefficient is independent of t and nonzero. The sum of absolute lower coefficients has a finite uniform bound for |t|≤1/2, so G_Σ cannot vanish for large |z| on this entire interval. This alone protects the first action where F_Σ vanishes. For example, if c is the absolute leading coefficient and M the sum of suprema of lower coefficient magnitudes, any |z|>max(1,M/c) suffices, in addition to ensuring eventual nonresonance of N,J.

If 3j+5n=0 then 9j+15n=0 and the z⁴ coefficient of F_Σ is a nonzero constant times t(1−t²). Consequently any zero of F_Σ in this interval satisfies t=O(1/|z|), uniformly: 1−t²≥3/4 and all lower powers have bounded coefficients. In G_Σ the z⁸ coefficient is exactly zero, while its z⁷ coefficient at t=0 is −576δ(j−n)⁶≠0. The linear t-dependence and bounded lower powers therefore imply nonzero G_Σ at all the F_Σ zeros as |z|→∞. An explicit threshold follows by choosing a rational strip |t|≤ε on which that z⁷ coefficient has at least half its magnitude at zero, bounding the F_Σ leading coefficient away from zero outside that strip, and then applying the same coefficient-sum argument twice.

As a separate leading-coordinate consequence, define r=δ(9j+15n)/(52n(n²−j²)). If |r|>3/8, eventually S₂ itself is nowhere zero on the closed cosine interval. If |r|<3/8, its normalized limiting polynomial has exactly one simple physical root t(1−t²)=r. The exact normalized polynomial converges uniformly in C¹ and the limiting derivative is bounded away from zero, so for all sufficiently large |z| it has exactly one such root, converging to the limiting root at O(1/|z|). The borderline |r|=3/8 is not classified by this assertion, but G_Σ still protects the open seam. Bounds and derivative statements are for the algebraic coefficients; no uniform small-ρ expansion through a triple endpoint or across degenerating physical shapes is asserted.

## Exact replay

```python
import sympy as s
n,j,z,t,D,m,A,B,dx,dy=s.symbols('n j z t D m A B dx dy',nonzero=True)
N=z*n;J=z*j+D/n;h=1-t*t
P=216*A**5*dy-648*A**4*B*dy+(216*m-144)*A**4*dx+432*A**3*B**2*dy+(-288*m+576)*A**3*B*dx+(297*m*m+576*m)*A**3*dy+432*A*A*B**3*dy+(-432*m-864)*A*A*B*B*dx+(-873*m*m-1728*m)*A*A*B*dy+(297*m**3+378*m*m)*A*A*dx-648*A*B**4*dy+(864*m+576)*A*B**3*dx+(855*m*m+1728*m)*A*B*B*dy+(-378*m**3-756*m*m)*A*B*dx+(-311*m**4+216*m**3)*A*dy+216*B**5*dy+(-360*m-144)*B**4*dx+(-279*m*m-576*m)*B**3*dy+(81*m**3+378*m*m)*B*B*dx+(-527*m**4-216*m**3)*B*dy+(469*m**5+938*m**4)*dx
terms=s.Poly(P,A,B,dx,dy,m).terms()
def calc(n,j,N,J):
 a=N-t*n;b=J-t*j;d=n-j
 F=(15*j*a**3-(6*j+15*n)*a*a*b+(-9*j+6*n)*a*b*b+9*n*b**3)+h*(a*(19*j**3-10*j*j*n-61*j*n*n+52*n**3)+b*(33*j*j*n-42*j*n*n+9*n**3))
 G=0
 for (i,k,x,_,e),c in terms:
  r=2-(i+k-(1-x))//2
  G+=c*a**i*b**k*d**e*j**(5-i-k-e)*h**r*(a if x else -n)
 return F,G
f,g=calc(n,j,N,J)
F,G=calc(N,J,n,j)
pf=s.Poly(s.expand((-(N-J)**2*f+(n-j)**2*F)/D),z)
pg=s.Poly(s.expand((-(N-J)**4*g+(n-j)**4*G)/D),z)
assert (pf.degree(),pg.degree())==(4,8)
assert s.factor(pf.nth(4)-(j-n)**3*(-D*(9*j+15*n)+52*n*(n*n-j*j)*t*(1-t*t))/D)==0
assert s.factor(pg.nth(8)-72*(j-n)**7*(3*j+5*n))==0
assert s.factor(pg.nth(7)+288*(j-n)**6*(-6*D*j-8*D*n+(3*j*j*n+2*j*n*n-5*n**3)*t)/n)==0
assert s.factor(pg.nth(7).subs({j:-5*n/3,t:0})+576*D*((j-n)**6).subs(j,-5*n/3))==0
print('exact fan coefficients verified')
```

## Integer improvement: every such fan eventually has exactly one second-prefactor zero

The previous leading-coordinate alternatives can actually be settled for all admissible integer labels. Since |n|,|j| are distinct positive integers,
`|r|≤15(|n|+|j|)/(52|n|·||n|−|j||·(|n|+|j|))≤15/52<3/8.`
Thus every fixed nonresonant unimodular fan eventually has exactly one simple S₂ zero on its open seam, and its actual first action is nevertheless never lost there. The limiting cosine is always in the strict interior; the algebraic zero shift and nonzero S₃ remain in fixed-k scope. This strengthening uses only integrality and is independent of the finite search.

An independent exact symbolic run confirmed both leading degrees and all three displayed coefficients, including the exceptional directional ratio.
