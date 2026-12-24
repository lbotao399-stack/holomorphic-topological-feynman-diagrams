# Generic fixed-base exact seven via the elliptic components at infinity

Consider four real-collinear holomorphic pins with the fourth translated to 0, fixed 0<d1<d2<d3 and displacement δ only in the fourth topological coordinate. The normalization and leading source sector are those of the displaced work. “Generic” excludes the proper algebraic locus where the fixed-pencil cut row loses one of its primitive or polarization projections. The [explicit d=(1,2,3) checks](MIXED_FOUR_TERMINAL_DISPLACED_ORDER_SIX.md) prove that this exceptional locus is proper. The following argument establishes exact minimal uncut order seven over C(z) and algebraic extensions of C(z) generically. It does not evaluate arithmetic constants or claim order seven over Q(z).

## Direct rational h compact model

Let h=w² and define Δ12=∏_{j≠1}(d1−d_j)∏_{j≠2}(d2−d_j), A(y)=(y−d1)(y−d2), D(y)=y²−h and P(y)=∏(y−d_i). The new genus-two model is
Y²=D(y)P(y).
For m=1,2 and j=0,1 let φ_{mj}=y^j A(y)dy/(D(y)^mY). These are compact second-kind de Rham classes; near branch points y=±w the Laurent series of each differential in the square-root coordinate is even before multiplying the local differential, so there is no residue. At infinity they also have no residue. Using the same transported adjacent real compact cycle pair as before, write W_m for the wedge period of φ_{m0},φ_{m1}. Then
C=−[(h−d1²)(h−d2²)(h−d3²)^2]/Δ12 · W_2,
C̃'=−(h−d3²)/(2Δ12) · W_1.
Use the common root-sheet/constant phase conventions from the earlier determinant; that same phase is immaterial in the nonvanishing test below. In particular both rational scalar rows can be reduced in the same four-dimensional Gauss–Manin system directly over Q(d,h), without verifying a parity descent by specialization. Reduction uses modular inversion of the square-free D P or elementary pole reduction at D, and the rank-six exterior-square gives the rational scalar cut operator by six-row cyclic elimination.

Verification of the scale: in the old coordinate X=(y−w)/(y+w), u_i=(w−d_i)/(w+d_i) and f(X)=X(X−1)∏(X+u_i). Put D_+=∏(w+d_i), D12,+= (w+d1)(w+d2). One has f(X)=−(2w)^4 D(y)P(y)/[(y+w)^6 D_+], so dX/√f=[√(−D_+)/(2w)](y+w)dy/Y. The old R(X) becomes (2w)^4 A/(D12,+ D²) and the old R̃ becomes (2w)^2 A/(D12,+ D). Wedging the pair 1,X contributes the extra factor 2w when replacing (y+w,y−w) by the standard order (1,y), so the square-root factor squares to a rational coefficient. Inserting the old C scale N=1/(V_Π γ_1 γ_2), and the old C̃′ relative scale C1²U/2, yields precisely the two formulas above. For example 1−u_i/u_j=2w(d_i−d_j)/[(w+d_i)(w−d_j)] establishes the simplification by substitution.

## No cut solution can have a finite nonzero limit at infinity

Take w→+∞ and a separating circle of fixed large radius enclosing the three finite branch points. Its inverse image is one separating circle, since it encloses three branch points. Each side is a genus-one surface with one boundary (Riemann–Hurwitz on a disc with three simple branch points). Thus compact H_1 has a direct sum basis of two inner cycles and two outer cycles. The inner cycles can be represented by fixed contours avoiding the three finite branch points. For the outer cycles use y=w ξ; fixed contours can enclose the cluster near ξ=0 collectively and portions of the branch configuration {−1,0,1,∞}, avoiding their endpoints. This gives a basis on the outer once-bordered surface as well. On those contours the period expansions in w^−1 converge (for inner contours in w^−2); the asymptotic analysis can therefore be done termwise, including differentiation. The inner curve limits to the fixed elliptic double cover branched at d1,d2,d3,∞. The outer normalization is
E: v²=ξ(ξ²−1), obtained by dividing the scaled Y by ξ.

On inner cycles φ_{2j}=O(w^−5), φ_{1j}=O(w^−3), both times convergent power series in w^−2. On outer cycles φ_{2j}=w^{j−7/2} times a convergent series in w^−1 and φ_{1j}=w^{j−3/2} times such a series. This follows directly from Y=w^{5/2} ξ v(1+O(w^−1)), A=w² ξ²(1+O(w^−1)), dy=w dξ and D=w²(ξ²−1), uniformly on the chosen contours. The full divided jump is C+4h∂_h C+(4/3)h²∂_h² C−(2/3)h C̃′. Euler derivatives preserve the indicated exponents. Therefore the single inner∧inner branch is O(w^−2); the four mixed branches are w^{1/2} times convergent power series in 1/w, never containing a constant term.

The sole outer∧outer branch is w² times a series in 1/w with NONZERO leading coefficient. On E the two normalized outer leading forms are ξ/(ξ²−1)^m ·dξ/v and ξ²/(ξ²−1)^m ·dξ/v. Modulo exact differentials the pair is (−ξ/4,−1/12) for m=2 and (ξ/2,1/2) for m=1 in units dξ/v. Relative to the ordered basis dξ/v, ξdξ/v, their wedge coefficients are −1/48 and −1/4 respectively. The C contribution at exponent h^1 receives the factor 1+4·1+(4/3)·1·0=5 from the differential operator. The full w² coefficient is thus [−5(−1/48)+(1/3)(−1/4)]/Δ12=1/(48Δ12) times the nonzero elliptic period determinant of the two outer cycles. That determinant is nonzero by nondegeneracy of the elliptic compact comparison pairing. The rational prefactors for the two cut rows are indispensable for this cancellation check.

Consequently no linear combination of the six cut functions can have a finite nonzero limit as w→+∞. A finite limit forces its sole w²-leading outer∧outer coefficient to zero; mixed terms either retain w^1/2 divergence or decay as motions of an integral-power series times w^1/2; inner terms decay. This proves nonzero uncut forcing for every fixed positive distinct d where the cut has its full rank six, without needing a generic indicial-degree computation.

## Transfer and minimal order

For generic fixed d use the direct rational-h cyclic equation; clear denominators to polynomial L. As in the [fixed-base calculation](MIXED_FOUR_TERMINAL_DISPLACED_UNCUT_ORDER_SEVEN.md), the actual jump is smooth on each interval between d_i² and is a compact cycle period throughout each interval. Its extension ρ has local distribution order ≤2 (C,C̃ bounded), so multiply L by the ninth power of each true-threshold factor to kill all defects. The large-h expansions of C,C̃ imply ρ=O(h^−1) with the corresponding derivative estimates, uniformly for each fixed d. The cutoff and Cauchy division argument from the d=(1,2,3) note then proves that P L F is a polynomial, where F(z)=−H(−z), z=−σ. Choosing a degree bound from the finite polynomial coefficients gives a finite exact interpolation; f_k are convergent fixed simplex moments over C. Thus the order-seven upper bound is valid for each such d.

The forcing cannot be zero. On the negative z ray F tends −(2/3)∫w_base/V≠0 (same scale-rescaling proof), whereas any cut solution with a finite nonzero limit is prohibited by the infinity argument. In applying that argument the variable h of the cut equation is z, whose continuation to the negative ray gives w=i√|z|, not positive w. The same contour expansions converge in a sector around that ray: choose branches of w and w^{1/2}, rotate the outer contours by using y=w ξ, leave the inner contours fixed, and use their common compact cycle basis at sufficiently large complex |w|. Leading nonzero powers and exponents are unchanged under this constant rotation; alternatively continue the w-series in a punctured large-w sector. No statement about real positivity of the large-|w| periods is needed. Therefore F is not a cut solution on its actual physical asymptotic ray. Apply the same rational-forcing map and finite-index monodromy norm argument (which only needs the rank-six cut and nonzero rational forcing) to obtain the algebraic-coefficient lower bound seven. This proves the generic result without an assumed uniform shifted polynomial degree at infinity.

## Exact outer reduction replay

```python
import sympy as s
x=s.symbols('x'); D=x*x-1; P=x; f=P*D
rows=[]
for power in (2,1):
    out=[]
    for j in (1,2):
        R=x**j/D**power
        for m in range(power,0,-1):
            C=s.cancel(R*D**m)
            C=s.rem(s.numer(C)*s.invert(s.denom(C),D,x),D,x)
            A=s.rem(C*s.invert((s.Rational(1,2)-m)*P*s.diff(D,x),D,x),D,x)
            R=s.cancel(R-(s.diff(A,x)*f+A*s.diff(f,x)/2)/D**m
                       +m*A*f*s.diff(D,x)/D**(m+1))
        out.append(R)
    rows.append(out)
assert rows==[[-x/4,-s.Rational(1,12)],[x/2,s.Rational(1,2)]]
wedges=[s.Matrix([[s.Poly(v,x).nth(j) for j in range(2)] for v in row]).det() for row in rows]
assert wedges==[-s.Rational(1,48),-s.Rational(1,4)]
assert -5*wedges[0]+wedges[1]/3==s.Rational(1,48)
```

### Real-mode sign convention
The displayed negative scales are for the transported complex curves using dX/√f=(√(−D_+)/(2w))(y+w)dy/Y and the corresponding constant sheet phase of the old C determinant. If instead the two adjacent intervals are evaluated using positive square roots √|D(y)P(y)| in both, then the same real-positive C and C̃′ are obtained with positive prefactors (h−d1²)(h−d2²)(h−d3²)^2/Δ12 and (h−d3²)/(2Δ12), respectively, multiplying the real interval determinants. This follows by taking absolute roots in the Möbius identity; the constant phase must not be counted twice. Both rows acquire the same fixed phase on changing convention, so the nonzero outer coefficient ±1/(48Δ12) is unaffected as a nonvanishing statement.