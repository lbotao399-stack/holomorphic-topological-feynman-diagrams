# Exact rational inner Gauss–Manin system: seven forms, residue transport, and removable affine-frame poles

This implements the inner genus-two connection used in the one-finite-source upper-bound construction. The implementation is exact rational arithmetic (and first jets for cross derivatives), not a fitted period differential equation. This note constructs the inner connection only; it neither measures the outer cyclic rank nor computes a minimal scalar operator.

## Reciprocal frame removes the apparent κ=S_i poles at source

Use x=1/M and Y= x³ Y_old. The new curve is
Y²=f(x)=∏_{i=1}^3 g̃_i(x),  g̃_i=(κ−S_i)+(h+A_i)x−κh x²
with S_i=d_j+d_k, A_i=d_jd_k, and deleted punctures are the two lifts at x=∞ and the four lifts of S(x)=hx²−1=0. The natural basis of the odd H¹ is
(1,x,x²,x³,x⁴,1/S,x/S) dx/Y.
The first five span the compact part plus the odd infinity residue (polynomial classes up to degree four are independent); the last two have independent residues at the two pairs of finite marked points. The leading coefficient of f is (−κh)^3, nonzero at κ=S_i at generic h, unlike the old chart. Passing a single simple branch to old M=∞ is now just passing it through finite x=0 in a smooth sextic, so no artificial point has to be removed for this rational frame. The actual forms from the two base densities simplify to
C inner multiplier −g̃_1g̃_2,
C̃′ inner multiplier −g̃_1g̃_2/S.
Indeed dM/Y_old=−x dx/Y and g_i(M)=g̃_i(x)/x². The first is already polynomial of degree ≤4; the second is decomposed by one ordinary quotient/remainder by S. Source factors and the common κ powers remain outside the inner integral exactly as in the cut formula.

## Formula for the rational connection matrices

Use formal derivatives t=h or κ of the coefficient field while holding x fixed. If a basis multiplier is b=B/S² with B polynomial in x, differentiation of b dx/Y gives R dx/Y with the exact numerator
N=f[B_t−2(B/S)S_t]−B f_t/2,  R=N/(f S²).
The quotient B/S is polynomial for every chosen basis row. The following two modular steps compute the class using only univariate rational polynomial arithmetic:

1. Remove the branch pole by a primitive U/Y with
U≡−2 N (S²)^−1 (f′)^−1 mod f.
Set N1=[N−(U′ f−Uf′/2) S²]/f; the division is exact.
2. Remove the doubled finite punctures by the primitive VY/S with
V≡−N1(f S′)^−1 mod S.
Set N2=[N1−((V′ f+V f′/2)S−Vf S′)]/S; again the division is exact.
3. Divide N2 by S. The quotient has degree ≤4, and the remainder has degree ≤1. Its seven coefficients in the displayed basis give the corresponding row of G_t. In particular no symbolic linear solve on period data is needed.

All inverses are computed in the displayed quotient rings, and exist precisely on the good locus (f square-free, S square-free, gcd(f,S)=1). These formulas themselves define explicit rational functions in h,κ. The replay evaluates them and their mixed derivatives at exact rational fibres using first jets. Over dual numbers a modular inverse does not require solving an expanded generic symbolic system: if A0 u0−1=q0 f0, then u1 ≡ (q0 f1−A1 u0)u0 mod f0. Ordinary polynomial division is differentiated by dividing the first coefficient after subtracting q0 f1. This makes both connection matrices and flatness witnesses cheap to regenerate.

## Exact independent checks

Take d=(1,2,3), h=16. The code checks κ=5/2,4,5. The two latter are the old apparent leading-coefficient poles S_i and happen to be good points of the binary sextic. At all three it exactly verifies
∂κ G_h+G_h G_κ = ∂h G_κ+G_κ G_h
with the convention ∂t P=G_t P for a period column. This equality compares nontrivial exact first jets of both rational matrices, not simply differentiation of an analytic approximation.

It independently evaluates the residue vector at the three unramified puncture pairs. For m=±1/√h, the two finite basic residues after multiplying by Y(m) are 1/(2h m),1/(2h); the other rows vanish there. The infinity residue coefficient column, after multiplying by √lead(f), is (0,0,−1,−r3,−r4,0,0). In each column, differentiate these rational coefficients and add the derivative of the square-root denominator (−∂t log f(m)/2 with moving m or −∂t log lead(f)/2 at infinity). Exact equality to G_t times the three columns holds at all three fibres, in both h and κ. This residue transport is an independent geometric check, including the motion of the finite marked points. Thus the cheap reciprocal frame actually crosses the apparent poles; the larger naive-frame order bound is not forced.

For comparison in the original M frame at h=16, κ=5/2, the compact rows have exactly zero residue block and the bottom-right 3×3 blocks are G_h=[[-3/32,0,0],[0,−503/2240,−139/6720],[0,−139/420,−433/2240]] and G_κ=diag(−3/5,0,0). The independent exact residue calculation agrees with both. This cross-check uses the old different residue basis, so matrix entries are not supposed to equal those in the reciprocal frame.

## Runnable replay

[Exact rational flatness and residue-transport replay](mixed_four_terminal_inner_reciprocal_replay.py).

The output includes the full rational G_h and G_κ at κ=5, and all six residue checks plus three flatness checks. This is a reproducible exact evaluator and test fixture, not a claim of symbolic outer integration or computed scalar cut rank.
