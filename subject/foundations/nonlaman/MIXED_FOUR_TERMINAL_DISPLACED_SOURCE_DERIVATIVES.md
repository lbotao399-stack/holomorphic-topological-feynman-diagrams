# First extra branch-source derivative: exact six-dimensional cut and order-seven uncut amplitude

This is a higher source Taylor coefficient of the same one-topologically-displaced terminal graph, not the leading coefficient repeated and not an all-exponentiated-source claim. The holomorphic pins are d1,d2,d3,0 on a real line with distinct 0<d1<d2<d3; only the fourth real coordinate is δ. Divide by the explicit product of the three branch sources in the source convention pinned in [the pinned source replay](MIXED_FOUR_TERMINAL_REAL_DISPLACEMENT_REPLAY.md) and differentiate once at zero with respect to the actual positive vertex-wave coefficient β on one of the two arms ending at the fourth pin. The derivative of the harmonic exponential after averaging the uniform split is (1/2)(1−t)M with M=Σ d_i P_i on the normalized three-terminal base. There is no central conjugate mean-shift term because u_x=u_y and its polynomial G vanishes. Thus the actual extra derivative is one half of the weighted amplitude studied below, multiplied by the same original −3π conjugate(x−y)/64. The harmless factor 1/2 is suppressed in all numerical cut rows. The other source factors are restored when interpreting the original Taylor coefficient.

Use σ=δ², κ_0=(1−t)M and let J_κ,K_κ be the previous scalar J,K with extra weight κ_0. Since κ_0 is independent of σ, the reduced amplitude is H_κ=J_κ+4σJ_κ'+(4/3)σ²J_κ''+(2/3)σK_κ. Changing to the spectral parameter h gives κ=M L0/L in homogeneous coordinates with L=L+L−, L0=hΣ−B and V=L−ΣL0. Both spectral densities become their previous densities times κ. For the K density the crucial exact derivative is
∂_h[κ ω̃]=∂_h[(M L0/L)(P Q L0/(Σ V))η_X]=(3/2)(M P Q L0/L²)η_X=3 κ ∂_h ω̃.
Indeed ∂_hκ=MΣV/L² and ∂_hω̃=(P Q/(2L))η_X. Thus the relative V and Σ poles in the K density are not ignored: both cancel exactly after differentiating the physical cut. On intervals cut by B<h the moving-face boundary term is zero since ω̃ vanishes there away from vertices; derivative integrands are locally integrable. The compact period therefore lives on exactly the same Kummer curve family.

## Rational-h cut row and exact noncancellation

In the direct genus-two model Y²=(y²−h)∏(y−d_i), let e_j be the elementary symmetric functions in the three d_i, and let y1,y2 be the unordered root coordinates. The extra multiplication is the symmetric rational function
κ(y1,y2)=[(e1 h+e3)(y1 y2+h)−(h²+e2 h)(y1+y2)]/[(y1²−h)(y2²−h)].
To derive it, let w²=h, U=∏(w−d_i)/(w+d_i), C1=∏(1+u_i)/(2wU), and X=(y−w)/(y+w). In the old monic quadratic chart M=(L+−L−)/2 (no division by w!), L+=X1X2,L−=U,L0=(1−X1)(1−X2)/C1. Hence κ=(2w²/C1)[U^−1/((y1+w)(y2+w))−1/((y1−w)(y2−w))]. Since C1=(2w)^2/∏(w−d_i), clearing the two denominators gives the rational formula above. It multiplies the old C row and multiplies three times the old C̃′ row. Split its symmetric numerator into separable terms and reduce the resulting curve forms modulo exact forms; all poles are second kind at the original branch points. This gives a rational-h row in the same six-component wedge system, with no change in curve or period rank.

At d=(1,2,3), w=4, taking a sign- and orientation-consistent row in the old basis and in order (01,02,03,12,13,23), the actual weighted jump C_κ+4h C_κ'+(4/3)h² C_κ''−(2/3)h C̃_κ' has row
(153733/17203200, −843721/3686400, −98147/163840, −41829107/51609600, −173869/81920, −200963/163840).
Its polarization vector remains (13/70,−4/105,−3/4,−1/4,0,0), so the primitive projection is nonzero. Its contraction with the signed cup row is −73561/30720, so the Tate projection is nonzero. The physical adjacent-interval cycle meets both components exactly as before. Combined with the generic fixed-pencil Sp4 proof and rational-h descent, this establishes exact homogeneous cut order six generically, over algebraic coefficients as well. Independent direct quadrature at this fibre compared the positive two-simplex weights and the real two-interval hyperelliptic representation with κ(y1,y2): C_κ gives 0.05251984304427115 versus 0.052519843044279424, and C̃_κ′ gives 0.006755441871924377 versus 0.006755441871925322. These numerical values are smoke tests of scale, not the nonvanishing proof.

## Infinity obstruction and uncut order seven

At infinity use the same separating contours as the leading-source generic theorem. At bounded y1,y2, κ has a bounded expansion (its leading value is e1−y1−y2), so the inner∧inner term is O(w^−2). With one outer variable an extra order at most w appears, so all mixed terms are w^(3/2) times convergent series in w^−1 and cannot contribute a nonzero constant. With both variables outer, write y=w ξ. Use S=e1, k=S/2−(d1+d2), and D_ξ=ξ²−1. The normalized outer form with each denominator ξ±1 has to first order in τ=1/w the numerator ξ^j(ξ+kτ), divided by D_ξ^m(ξ±1), in the elliptic units dξ/v, v²=ξ(ξ²−1). This follows from A=w²(ξ²−(d1+d2) ξτ+O(τ²)) and the expansion 1/Y=w^−5/2 (1+Sτ/(2ξ)+O(τ²))/(ξ v). For each m the leading wedge determinant is the same for the plus and minus denominators, so the combined weighted outer∧outer w³ term cancels. The first jets of those determinants are
m=2: plus −1/96−kτ/48, minus −1/96+kτ/48;
m=1: plus −1/24−kτ/12, minus −1/24+kτ/12.
They follow by the same rational second-kind reduction as previously, and exact replay is below. The coefficient U^−1=1+2Sτ+O(τ²) in the plus term changes the combined first jets (including the 1/2 from 2/(w C1)) to −S/96−k/48 for m=2 and −S/24−k/12 for m=1. The C prefactor with the Euler derivatives multiplies the remaining h^1 leading by −5/Δ12, while the differentiated K row has the factor 3κ and gives +1/Δ12 times the m=1 first jet after the final −2h/3. Therefore true weighted outer∧outer has nonzero w² leading coefficient +d3/(48Δ12) times the elliptic determinant, in the complex convention. Taking the other common fixed phase changes both rows together. As for the leading coefficient, these convergent contour expansions hold along the actual negative physical z ray after the corresponding complex w continuation.

For the uncut weighted function F_κ(z)=−H_κ(−z), C̃_{κ,∞}=∫w_base M/V>0 because all d_i>0, so F_κ tends −(2/3)C̃_{κ,∞}. No cut solution can have that finite nonzero limit: the only outer∧outer branch grows as w², mixed branches never have exponent zero, and inner decays. Thus the rational cut operator has nonzero forcing on F_κ. The same distribution transfer applies (both densities bounded, ρ_κ order≤2, ninth powers at the true thresholds kill defects; C̃_{κ,∞} subtraction required). Clearing denominators gives a polynomial forcing with finite exact simplex-moment interpolation, hence homogeneous order seven over C(z). The rational forcing map and finite-index norm from the leading case apply unchanged: the weighted cut is rank-six with primitive and trivial constituents, rational in h, and the comparison loop fixes its Tate line. Consequently order seven is also minimal over algebraic extensions of C(z) generically. No arithmetic claim is made over Q(z), and this is one Taylor derivative, not the full source exponential.

## Exact weighted cut row replay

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
    S=s.cancel(x**(j+3)*R)/x**3
    for m in [3,2,1]:
        E=s.Poly(f,x).as_expr().diff(x)/(2*x**m)-m*s.Poly(f,x).as_expr()/x**(m+1)
        sc=s.Poly(s.cancel(x**3*S),x).nth(3-m); ec=s.Poly(s.cancel(x**3*E),x).nth(3-m)
        S=s.cancel(S-sc/ec*E)
    SP=s.Poly(S,x)
    if SP.degree()>3:
        SP=s.Poly(s.cancel(S-SP.nth(4)*s.diff(f,x)*s.Rational(2,5)/2),x)
    assert SP.degree()<=3
    out.append([s.factor(SP.nth(i)) for i in range(4)])
 return s.Matrix(out)
R=(x+Ulist[0])*(x+Ulist[1])*(x-1)**2/x**2
Rt=(x+Ulist[0])*(x+Ulist[1])/x
W1=rw(R*(1-x)); W2=rw(R*(1-x)/x)
B1=rw(Rt*(1-x)); B2=rw(Rt*(1-x)/x)
pairs=list(combinations(range(4),2))
row=lambda Z:s.Matrix([[Z[:,[i,j]].det() for i,j in pairs]])
def wedgeG(G):
 X=s.zeros(6,6)
 for z,(i,j) in enumerate(pairs):
    for c in range(4):
        for k,l,v in [(c,j,G[i,c]),(i,c,G[j,c])]:
            if k!=l: X[z,pairs.index(tuple(sorted((k,l))))]+= v if k<l else -v
 return X
A=N/(2*U*C1)*(row(W1)-U*row(W2)); At=3*N*C1**2*U/(2*2*U*C1)*(row(B1)-U*row(B2))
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
assert (R0*J.T)[0]!=0
print('primitive row: PASS; Tate contraction', (R0*J.T)[0])
```

## Exact outer jets

```python
import sympy as s
x,v,k,S=s.symbols('x v k S'); D=x*x-1; P=x; f=P*D
def reduce(R,m):
    for h in range(m+1,0,-1):
        C=s.cancel(R*D**h)
        C=s.rem(s.numer(C)*s.invert(s.denom(C),D,x),D,x)
        A=s.rem(C*s.invert((s.Rational(1,2)-h)*P*s.diff(D,x),D,x),D,x)
        R=s.cancel(R-(s.diff(A,x)*f+A*s.diff(f,x)/2)/D**h
                   +h*A*f*s.diff(D,x)/D**(h+1))
    return R
weighted=[]
for m in (2,1):
    ds=[]
    for sign in (1,-1):
        pol=[reduce(x**j*(x+k*v)/(D**m*(x+sign)),m) for j in (0,1)]
        det=s.expand(s.Matrix([[s.Poly(p,x).nth(j) for j in (0,1)] for p in pol]).det())
        ds.append(det)
    assert ds[0].subs(v,0)==ds[1].subs(v,0)
    weighted.append(s.expand((ds[0]-ds[1]+2*S*v*ds[0])/2).coeff(v,1))
assert weighted==[-S/96-k/48,-S/24-k/12]
assert s.expand(-5*weighted[0]+weighted[1])==(S+2*k)/96
```

### The remaining first-order arm direction
Differentiation by the actual source on the arm ending at the base pin d3 instead gives phase average [(1−t)M+d3]/2, still with no central mean-shift term. Thus its normalized function is one half of H_κ+d3 H, the weighted result plus d3 times the leading unweighted one. Both z-arm source derivatives coincide by equal terminal and identical split integration. The d3-arm case also has exact orders six/seven generically: at d=(1,2,3),w=4 the weighted and unweighted cut rows have negative entries in each of their last two positions (polarization has zeros there), and both Tate contractions are negative, so the positive linear combination retains both sectors. In the common complex convention its outer w² coefficient is [d3/(48Δ12)+d3/(48Δ12)] times the outer elliptic determinant, nonzero. Its uncut half-line limit is likewise a nonzero sum of same-sign limits. This covers each of the three individual first source derivatives, not all linear combinations of them or higher degrees.

### Uniform upper bounds for every finite branch-source Taylor coefficient
For this particular one-terminal displacement, each finite differentiation of the source-product quotient at zero produces a polynomial P(κ0) after integrating the independent split variables: the harmonic phase is a linear combination of κ0 and the fixed terminal holomorphic coordinates, and the central mean-shift term still vanishes identically. On the cut replace κ0 by κ above. The exact general cancellation is
∂_h[P(κ)ω̃]=[P(κ)+2κP'(κ)] · (P_base Q_base/(2L))η_X,
where P_base,Q_base are base projective barycentrics and the prime on the polynomial means its ordinary derivative. This follows from κ'ω̃=2κω̃' and remains valid at κ=0 by polynomial identity; the relative poles V and Σ cancel for every such finite source weight. The rational κ in y1,y2 is a finite sum of separable rational products, so any polynomial in it remains so. The same Vandermonde antisymmetry turns each symmetric product into a finite sum of wedges of second-kind forms, with poles only at hyperelliptic branches y=±w and possibly infinity. All finite source cut rows therefore belong to the same rational-h rank-six compact connection. Their uncut amplitudes each admit some homogeneous scalar ODE of order at most seven over C(z), by cyclic elimination to order ≤6 and the same polynomial forcing transfer. Here the locally bounded densities use boundedness of P on the finite real κ range; C̃_{P,∞}=∫w_base P(M)/V may vanish. The exact minimality argument was run only for the listed individual first derivatives and the leading term; no minimality or uniform finite-order equation is claimed for unrestricted source exponentials.