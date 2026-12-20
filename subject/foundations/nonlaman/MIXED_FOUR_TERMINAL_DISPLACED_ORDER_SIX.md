# Exact order six for the displaced four-terminal cut

This concerns four distinct holomorphic pins on the real line, with only the fourth pin given real-topological displacement δ. Translate that fourth holomorphic pin to 0, and choose fixed base pins d=(d1,d2,d3) in the open positive ordered chamber. The leading source coefficient, with previous normalization −3π conjugate(x−y)/64, is H(σ)=J(σ)+4σJ'(σ)+(4/3)σ²J''(σ)+(2/3)σK(σ), where σ=δ² and the prime here differentiates σ. This is the actual displaced angular amplitude in this sector, not a distance-substituted scalar.

Above the largest threshold, write h=w²>max d_i² and use homogeneous first-three simplex weights P,Q,S, Σ=P+Q+S, M=Σ_i d_i P_i, B=Σ_i d_i²P_i. Put L0=hΣ−B, L±=wΣ±M, L=L+L−=hΣ²−M² and V=ΣB−M². The six-line double cover has 𝒲²=PQS L0L and holomorphic form η_X=Ω/𝒲. The density form for J is ω=(P Q L0²/L²)η_X, and the first-power Cauchy density underlying K (whose Cauchy kernel is squared) is ω̃=(P Q L0/(Σ V))η_X with the justified relative/improper interpretation. Its h derivative at fixed barycentrics is the exact simple identity
∂_h ω̃ = ω̃(Σ/L0−Σ²/L)/2 = (P Q/(2L))η_X,
because V=L−Σ L0. Thus the potential extra poles V=0 and Σ=0 disappear from the actual K jump. The derivative commutes with the real density integration on every compact h interval above max d_i², where L0 and L stay uniformly away from zero on the closed affine simplex and the original integrable vertex bounds apply. The new differential has polar support only on the same rational tree from L± as the old scalar form, and it admits a compact lift. Equivalently its following second-kind reduction verifies the compact representation directly. No claim is made that the undifferentiated Cauchy density ω̃ is compact.

Write C_h for the J density and C̃_h for the density underlying K. Across σ=-h, the usual upper-minus-lower jump divided by −2πi is
C + 4h C' + (4/3)h² C'' − (2/3)h C̃'
(h derivatives). For C̃ this follows from K=−∂σ of its first-power Cauchy transform; the first-power transform is defined by one off-support subtraction, since its density tends to a positive constant; this subtraction does not change the derivative or the jump and the h derivative is taken on a smooth support interval. In local coordinate w the jump is C+(5/3)w ∂_w C+(w²/3) ∂_w² C−(2/3)w² C̃'.

## Common six-period system and exact nonvanishing

Use the same genus-two curve and root coordinates as [the genus-two period connection](MIXED_FOUR_TERMINAL_GENUS_TWO_PERIOD_CONNECTION.md). Define u_i=(w−d_i)/(w+d_i), U=∏u_i, V_Π=∏(1+u_i), C1=V_Π/(2wU), γ_i=(w+d_i)∏_{j≠i}(1−u_i/u_j). The existing row for C comes from the exterior product of the two reduced second-kind forms with rational kernels X^j R(X) for j=0,1, R(X)=(X+u1)(X+u2)(X−1)²/X² and scale N=1/(V_Π γ_1 γ_2). The two forms for C̃' replace R by R̃=(X+u1)(X+u2)/X and scale by N C1² U/2: in the monic two-root chart L+=ξ1ξ2, L−=U, and each P,Q is the product (ξ1+u_i)(ξ2+u_i)/γ_i. Comparing its multiplier P Q/(2L) against P Q L0²/L² gives exactly this scale ratio after changing the two one-variable kernels. The denominator X=0 is a branch point, so all named rational-coordinate poles reduce as second-kind curve forms via d(Y/X^m); no residual puncture period remains. Derivatives of C use the same exterior-square Gauss–Manin connection.

At the exact regular fibre d=(1,2,3), w=4, in ordered pairs (01,02,03,12,13,23) of the basis forms X^j dX/Y, the final cut coefficient row is
(−3039/163840, −1695053/15482880, −15193/98304, −15351433/30965760, −43895/49152, −38227/32768).
The polarization line is represented (up to scalar) by the wedge coefficients of the inverse skew cup matrix:
(13/70, −4/105, −3/4, −1/4, 0, 0).
The cut row is plainly not on that line, so its primitive projection is nonzero. This avoids inferring anything from sign-definiteness alone and catches possible cancellation between the C and K contributions. The generic nonzero result follows algebraically across fixed d pencils in the positive chamber.

By the fixed-base monodromy proof in [the fixed-base monodromy proof](MIXED_FOUR_TERMINAL_FIXED_BASE_MONODROMY.md) the primitive subsystem on the w-pencil has full SO5 connected monodromy. The same real doubled triangle cycle has nonzero primitive component because its holomorphic period is positive; the actual form has nonzero primitive component by the exact row above. Irreducibility gives a rank-five subquotient of the branch orbit of the actual jump. Hence no homogeneous scalar ODE of order <5 with rational or algebraic coefficients exists for this generic one-terminal displaced physical amplitude. Pullback between h,w,σ,δ does not weaken the rank bound (finite covers retain the connected monodromy). The cut itself lies in the explicit rank-six exterior-square system. The polarization computation below sharpens its exact minimal order to six; the uncut lower bound is six for rational and algebraic coefficients by the finite-index norm argument below. This is NOT an order-six upper bound on the original full definite Cauchy amplitude, nor a statement for arbitrary independent displacements or the fully exponentiated all-source function.

## Runnable exact replay

The program builds local first jets of the genus-two connection without computing symbolic parameter denominators, then combines the exact second-order differentiation of the scalar period row with the independent reduced K derivative row. A0 and B0 are the C and C̃' rows; R0 is the actual jump row.

```python
import sympy as s
from itertools import combinations
x,w=s.symbols('x w'); ds=(1,2,3); w0=s.Integer(4)
Ulist=[(w-d)/(w+d) for d in ds]; U=s.prod(Ulist); V=s.prod(1+u for u in Ulist); C1=V/(2*w*U)
g=[(w+di)*s.prod(1-Ulist[i]/Ulist[j] for j in range(3) if i!=j) for i,di in enumerate(ds)]
N=s.factor(1/(V*g[0]*g[1]))
f=x*(x-1)*s.prod(x+y for y in Ulist)
f0,f1,f2=[s.Poly(s.diff(f,w,k).subs(w,w0),x).as_expr() for k in range(3)]
p=lambda a:s.Poly(a,x,domain=s.QQ)
def gg(j):
    R0=p(-x**j*f1/2); R1=p(-x**j*f2/2)
    fp0=p(s.diff(f0,x)); fp1=p(s.diff(f1,x)); P0=p(f0); P1=p(f1)
    inv=s.invert(fp0,P0)
    Q0=(-2*R0*inv).rem(P0)
    T0=(Q0*fp0+2*R0).exquo(P0)
    Q1=((T0*P1-Q0*fp1-2*R1)*inv).rem(P0)
    G0=(R0-Q0.diff()*P0+Q0*fp0/2).exquo(P0)
    G1=(R1-Q1.diff()*P0-Q0.diff()*P1+Q1*fp0/2+Q0*fp1/2-G0*P1).exquo(P0)
    return [[G.nth(i) for i in range(4)] for G in (G0,G1)]
gr=[gg(j) for j in range(4)]
G0,G1=[s.Matrix([g[k] for g in gr]) for k in range(2)]
print('G0',G0);print('G1',G1)
def rw(R):
 out=[]
 for j in range(2):
    S=s.cancel(x**(j+2)*R)/x**2
    for m in [2,1]:
        E=s.Poly(f,x).as_expr().diff(x)/(2*x**m)-m*s.Poly(f,x).as_expr()/x**(m+1)
        sc=s.Poly(s.cancel(x**2*S),x).nth(2-m); ec=s.Poly(s.cancel(x**2*E),x).nth(2-m)
        S=s.cancel(S-sc/ec*E)
    out.append([s.factor(s.Poly(S,x).nth(i)) for i in range(4)])
 return s.Matrix(out)
R=(x+Ulist[0])*(x+Ulist[1])*(x-1)**2/x**2
Rt=(x+Ulist[0])*(x+Ulist[1])/x
W=rw(R); Wt=rw(Rt)
pairs=list(combinations(range(4),2))
row=lambda Z:s.Matrix([[Z[:,[i,j]].det() for i,j in pairs]])
def wedgeG(G):
 X=s.zeros(6,6)
 for z,(i,j) in enumerate(pairs):
    for c in range(4):
        for k,l,v in [(c,j,G[i,c]),(i,c,G[j,c])]:
            if k!=l: X[z,pairs.index(tuple(sorted((k,l))))]+= v if k<l else -v
 return X
A=N*row(W); At=N*C1**2*U/2*row(Wt)
at=lambda Z,k=0:Z.applyfunc(lambda z:s.factor(s.diff(z,w,k).subs(w,w0)))
A0,A1,A2=[at(A,k) for k in range(3)]; B0=at(At)
S0,S1=wedgeG(G0),wedgeG(G1)
R0=A0+s.Rational(5,3)*w0*(A1+A0*S0)+w0*w0/3*(A2+2*A1*S0+A0*(S0*S0+S1))-s.Rational(2,3)*w0*w0*B0
print('A0',A0);print('B0',B0);print('R0',R0)
c4=p(f0).nth(4); c3=p(f0).nth(3)
J=s.Matrix([[0,0,s.Rational(4,3),4,-8*c4/3,4*c3/3]])
print('J',J)
Jmat=s.zeros(4,4)
for (i,j),val in zip(pairs,J): Jmat[i,j]=val; Jmat[j,i]=-val
I=Jmat.inv(); pol=s.Matrix([[I[i,j] for i,j in pairs]]); print('pol',pol)
assert s.Matrix.vstack(R0,pol).rank()==2
assert (R0*J.T)[0] == -s.Rational(15707,18432)
print('primitive row: PASS')
```
The exact output for R0 and the polarization line is printed above.

### Cup sign, cycle and jump-to-uncut details
In the local parameter z=X^−1/2 at infinity, choose Y=z^−5√(1+c4 z²+c3 z⁴+⋯). The signed basis differentials are −2 z^(2−2i)(1+c4 z²+c3 z⁴+⋯)^−1/2 dz. The compact cup convention in the replay is Res[(∫d^i)d^j] at infinity; it gives J03=+4/3 from (−2z³/3)(−2z^−4), J12=+4, J13=−8c4/3, J23=+4c3/3 and J01=J02=0. Thus the invariant polarization wedge is proportional to the inverse cup matrix rather than the cup row itself; changing the common cup sign leaves its line unchanged. The exact SymPy check tests linear independence from that invariant line, not a potentially misidentified coordinate of a primitive vector.
For h>max d_i², follow the physical positive real barycentric triangle on the sheet 𝒲>0. Its doubled closure caps at the three coordinate pair nodes; in the hyperelliptic root model this is the product of the two adjacent real intervals doubled to compact cycles, as previously normalized. The holomorphic Ω/𝒲 period on that swept cycle is nonzero since the branch sheet integral is positive and doubles with the same orientation. Hence the cycle has a nonzero primitive projection. This fact and nonzero form projection alone do not assert that a specific contracted primitive period at a specific basepoint is nonzero. Rather, irreducibility of the five-dimensional local system implies that the monodromy orbit of a nonzero primitive cycle spans all of it, and the equivariant period-germ map defined by a nonzero primitive class has zero kernel. Therefore the continuation orbit of the actual jump contains a rank-five irreducible subquotient. No inference is made merely from a finite Weyl group orbit or from positivity of a meromorphic integrand. The old relative K density disappears from that argument because its derivative is the absolute compact-period form just computed.
Both determinations of the uncut H at −h arise by analytic continuation around the threshold locus from its positive physical germ. For a rational-coefficient homogeneous ODE of order k, the two continuations and their difference lie in the same k-dimensional solution space. For an algebraic-coefficient ODE the two determinations may lie on different coefficient sheets. Restricting to a common finite cover, their continuation spaces each have dimension at most k, and the continuation module of their difference is a subquotient of the direct sum. Its irreducible rank-five constituent must occur in at least one of the two branch modules, giving k≥5 even in this case. This naive argument alone does not transfer the extra rank-one polarization constituent to the same branch module; the norm argument below does so. The overall mixed amplitude factor −3π conjugate(x−y) λ_1λ_2λ_3/64 is fixed nonzero after taking the named leading source coefficient and d1≠d2, hence does not affect the bound; see the pinned source and sign discussion in [the pinned source and sign replay](MIXED_FOUR_TERMINAL_REAL_DISPLACEMENT_REPLAY.md).
Independent numerical check of the K derivative cut scale at d=(1,2,3), w=4: the genus-two determinant with the new kernels gives 0.0013061572857717831505808; direct original positive two-simplex integration of sqrt(PQ/S)/[2 sqrt(h−B)(h−M²)^(3/2)] gives 0.00130615728562265077067292, with endpoint truncations (absolute difference <1.5×10^−13). This supports the scale; the normalization proof and row replay themselves are exact.

### Sharpening: exact order six for the cut, rational uncut lower bound six
The same exact row R0 has contraction Σ_{i<j} R0_{ij} J_{ij}=−15707/18432 at d=(1,2,3),w=4, so its polarization projection is also nonzero as an algebraic section. The physical cycle is, up to nonzero orientation/normalization, the wedge of the two compact lifts of adjacent real root intervals (b1,b2) and (b2,b3). These lifts share exactly the ramification point b2 and their tangent lines there are transverse in a square-root coordinate, so their skew intersection is ±1. Hence the cycle's polarization projection is nonzero as well. The exterior-square module for connected Sp4 is the direct sum of two nonisomorphic irreducibles, the rank-five primitive module and the trivial line. The actual cycle projects nontrivially to both, so its orbit generates both; the period-germ map is nonzero on both and injective on their direct sum, since no irreducible is repeated. Thus the cut has a six-dimensional analytic continuation span over every finite algebraic cover. Its rank-six exterior-square system supplies the matching upper bound, so the cut's minimal homogeneous scalar ODE order over rational or algebraic coefficients (in w, equivalently for the lower bound after finite pullback) is exactly six generically. For the uncut amplitude the same continuation argument gives lower bound six over rational coefficients in σ or δ: both jump determinations are solutions of the same single-valued equation. For algebraic coefficients the two-sheet caveat is addressed by the following norm argument. No uncut upper bound of six is asserted.

### Closing the algebraic-coefficient sheet issue by a monodromy norm
Continue the positive physical germ to a regular h*>max d_i², choosing the determinations above and below its Stieltjes ray. These are two local continuations to the same point: the cut density is analytic near h*, so the Hankel contour representation supplies their respective germs across this ordinary point. Compare the two continuation paths from the same starting point, making them coincide until just before the leftmost threshold and then pass respectively above and below the threshold segment. The resulting comparison loop g can be chosen to wind around the physical threshold segment, which is strictly in h>0 because d_i>0, without winding around h=0. Its action (after transporting germs to a common basepoint) gives Δ=(g−1)F up to sign, where F is one actual physical determination. Additional finite singularities can be avoided by small path perturbation. Since w=√h is preserved by g, and all cut row coefficients above are rational functions of w and the fixed d, g acts on the same six-dimensional cut period module W. Its action on the polarization line is trivial: the curve continuation is symplectic, so its exterior square fixes the invariant line, with no square-root-of-h sign in these rational coefficients.
Suppose F satisfies an algebraic-coefficient linear homogeneous ODE of order k. Pass to a normal finite cover (or the normal finite-index subgroup N of the ordinary punctured-domain group) trivializing those coefficients and the w sheet. Let M be the continuation span of F under N; dim M≤k. Then gM is its conjugate N-module. The N-module W generated by Δ has rank six and is the direct sum of V5 and a trivial line T, as proved above. Since Δ lies in M+gM, V5 occurs as a composition factor of M or gM; it occurs in M in either case, because the V5 representation is stable under conjugation by g (it extends to the cut representation containing g). For some integer m>0, g^m belongs to N. The telescope Σ_{j=0}^{m−1}g^jΔ=(g^m−1)F belongs to M∩W and has T-component m times the nonzero T-component of Δ. The semisimplicity of W implies its N-span contains T. Thus M contains both composition factors V5 and T, so dim M≥6. This rules out orders below six even with algebraic coefficients. As before, the existence of an uncut order-six equation is not asserted.

### Explicit no-hidden-sign check for the norm
In the monic root chart the two-cover equation reads 𝒲²=[U/(C1 Γ_γ)] f(ξ1)f(ξ2), with Γ_γ=∏γ_i. Using γ_i=(w+d_i)∏_{j≠i}(1−u_i/u_j), the signed product is Γ_γ=−Δ_u²(2w)^3/(U² V_Π). Consequently U/(C1 Γ_γ)=−[U²/(2w Δ_u)]²: the only square root needed to identify covers is the rational function ±i U²/(2w Δ_u). The normalization determinant, root Jacobian and cut rows are rational in w and the u_i, while interchanging ξ1,ξ2 is already absorbed by the alternating exterior pairing. Replacing the real second-interval sqrt|f| by the fixed complex Y multiplies one chosen initial cycle by a constant phase, not by a parameter-dependent radical. The cycle is a compact wedge period; the only formerly relative density has been replaced by the exact differentiated form, so no relative-chain sheet factor remains. Thus in a neighbourhood of the common regular basepoint W is the image of a globally defined exterior-square local system on the punctured w-plane under the rational cut row. The g loop lifts closed because its net winding about h=0 is zero; the image W is g-stable, and its Tate component is fixed because every compact curve continuation preserves the cup pairing (a possible hyperelliptic sign is squared away in the exterior square). This verifies the sign and stability requirements for the finite-index norm.

At the fixed base (1,2,3), the [full uncut calculation](MIXED_FOUR_TERMINAL_DISPLACED_UNCUT_ORDER_SEVEN.md) finds exact minimal order seven and makes the subtraction at infinity explicit.
