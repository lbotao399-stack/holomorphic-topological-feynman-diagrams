# Every triple shortest reciprocal shell keeps its shortest physical action

This note treats the fully nonresonant case and combines with the independently proved resonant fans to cover **all triple shortest shells** in the fixed-source torus amplitude. It is not a theorem for arbitrary two-pair seams or an arbitrary holomorphic-topological graph.

## Geometry and exact signed coefficient

Choose reciprocal shortest representatives k=(x,y), l=(X,Y) with normalized mutual cosine +1/2, so the three reciprocal pairs are represented by k, l, l−k. Any triple at cosine −1/2 can be put in this convention by reversing one representative. They form a unimodular basis: the determinant δ=xY−yX is ±1 (the centered-coset argument applies). Let λ be the common length and divide the leading relative coefficient by the common normalization π/(4√λ), corresponding to power ρ^(5/2). Assume first that all three pairs have distinct nonzero absolute source labels with a=(1,1), b_source=(0,1), d=(1,−1), the physical covector. Define
```
D=x²−xX+X²,
E=xX(X−x),
W=2XY−Xy−Yx+2xy.
```
Then the sum of the complete relative S₂ contributions from all three pairs is
`S₂ = 4[10D³+8D²W+3E²]/(27E²).`
Both light circle terms are included in the exact distinct-label single-pair coefficient used here. The shortest-shell normalization is common to the three pairs. In particular this formula is signed: for fixed x,X and determinant branch it can be positive or negative as y,Y vary.

The frame along k has projected labels n=x+y,j=y, other labels N=X+Y,J=Y, and transverse coordinates A=(2N−n)/√3, B=(2J−j)/√3. For l exchange the two basis vectors; for l−k use l as its companion at cosine +1/2. In the three frames the oriented transverse determinants are δ,−δ,−δ respectively. The denominator A j−B n is −2δ/√3 in the first frame. Thus, after clearing the common factors, the three signed contributions combine with weights −,+,+ in the polynomial identity below. That identity leaves the overall factor 4/27, not 8/27.

## Exact noncancellation and full sign characterization

Because δ=±1, gcd(x,X)=1. Reducing D modulo x, X, and X−x gives respectively X², x², and x². It follows that gcd(D,E)=1. If the signed numerator R=10D³+8D²W+3E² were zero, then D² would divide 3E² and consequently D² would divide 3. This forces D=1, impossible under E≠0, since 2D=x²+X²+(X−x)²≥3. Thus the leading prefactor never cancels, and the true physical action is exactly 2πλ. There is no higher-prefactor exception on fully nonresonant triple strata. Since gcd(x,X)=1, D is odd, and one of x,X,X−x is even. Therefore R≡2 mod 4 and the exact absolute relative coefficient obeys |S₂|≥8/(27E²).

For prescribed coprime x,X with E≠0 and determinant branch δ, choose one solution y₀,Y₀. All solutions are y=y₀+sx,Y=Y₀+sX, s∈ℤ, and W=W₀+2sD, so R(s)=R(0)+16sD³. Thus the sign is exactly negative for s<−R(0)/(16D³) and positive above that threshold. The threshold is never an integer, by the preceding argument; at most finitely many excluded s correspond to a resonant constituent. This is an exact sign rule, not a positive-definite sign assertion. For example the audited seam endpoint (x,X,y,Y)=(1,2,2,3) has S₂=310/9.

If a constituent instead has a zero/repeated-absolute-value integer label, the distinct formula is not substituted there. The fully resonant-family proof (vertical, opposite, zero-a, both horizontal index signs) independently guarantees survival of the first action on every such complete shell, including its third constituent. Taken together the results establish the no-gap conclusion at every triple tie, with the fully nonresonant triple always having the unraised power ρ^(5/2).

## Symbolic replay

```python
import sympy as s
x,X,y,Y=s.symbols('x X y Y')
def f(x,y,X,Y):
    n,j=x+y,y
    A,B=2*(X+Y)-n,2*Y-y
    return (15*j*A**3-(6*j+15*n)*A*A*B+(-9*j+6*n)*A*B*B+9*n*B**3)+3*(A*(19*j**3-10*j*j*n-61*j*n*n+52*n**3)+B*(33*j*j*n-42*j*n*n+9*n**3))
D=x*x-X*x+X*X
E=x*X*(X-x)
W=2*X*Y-X*y-Y*x+2*x*y
delta=x*Y-y*X
p=-X**2*(X-x)**2*f(x,y,X,Y)+x*x*(X-x)**2*f(X,Y,x,y)+x*x*X*X*f(X-x,Y-y,X,Y)
R=10*D**3+8*D*D*W+3*E*E
assert s.expand(p-12*delta*R)==0
S2=s.cancel(p/(81*delta*E**2))
assert s.cancel(S2-4*R/(27*E**2))==0
assert S2.subs({x:1,X:2,y:2,Y:3})==s.Rational(310,9)
u=s.symbols('u')
assert s.expand(R.subs({y:y+u*x,Y:Y+u*X},simultaneous=True)-R-16*u*D**3)==0
print('triple polynomial factor and affine sign rule verified')
```

The [closed resonant proof chain](torus_negative_horizontal_resonant_shells_no_gap.md) supplies every omitted triple, while the [vertical geometry](torus_vertical_shortest_shells_no_action_gap.md) excludes triples at that first prefactor zero. Independent exact replay verified the nonresonant polynomial factor, the checked fixture, and the affine sign rule.
