# The W→Z full-axis reduction has at most one dilogarithmic master

Scope: the actual signed n10 positive-axis W→Z reduction, with original raw outer widths X,Y held fixed positive and the exact same signed numerator P_* and physical prefactor convention as definite_w_exact_elementary_first_raw_endpoint.md and definite_w_then_z_elementary_conic_dilog.md. No claim about evaluating or deciding the arithmetic of the remaining X,Y integral. This reduces the function basis substantially even for an arbitrary polynomial of the same W degree.

Write a(W,Z)=a0+a1 W and d(W,Z)=d0+d1 W, where all four old coefficients are affine in Z. Set T=sqrt(a0), S=sqrt(d1), and h=p^T adj(A(Z)) e, so that a1 d0−a0 d1=h². All roots on the physical positive axis are chosen positive as in the prior proof. The polynomial P_*=sum_{n=0}^{13} p_n(Z) W^n is signed.

## 1. Exact coefficient of the W logarithm

Use t=sqrt(a(W,Z)), W=(t²−a0)/a1 in the W integral. Its integrand is the rational even form
    f(t,Z) dt = 2 sum_n p_n a1^(6−n) (t²−a0)^n / [t^16 (d1 t²+h²)^7] dt.
The only finite poles are 0 and ±i h/S (unless they merge). Evenness makes the residue at zero vanish and gives opposite residues at the other two. Denote by ρ(Z) the residue at +i h/S in the t plane. It is equally the residue in W at W_* = −d0/d1 on the branch sqrt(a(W_*))=i h/S, since the local W↔t map is étale when h≠0. Taking exactly the W Taylor coefficient of order 6 gives
    ρ = -i sum_{n=0}^{13} sum_{j=0}^{min(n,6)}
        (-1)^n p_n binom(n,j) binom(-17/2,6-j)
        d0^(n−j) a1^(6−j) h^(2j−29) S^(15−2n).
In particular there are no denominators in a1 or d0 in this coefficient, including at their zeros. This follows by expanding W^(n) about W_*, expanding a^(−17/2) there, and using a(W_*)=−h²/d1.

The rational exact part of the t form can be chosen over the old rational function field in Z. Indeed its nonexact rational remainder is
    ρ[(t−i h/S)^(−1)−(t+i h/S)^(−1)]dt;
ρ and i h/S are both odd under S→−S, so their product and the combined remainder are rational in Z. Rational Hermite reduction then produces one rational primitive of the exact part. Evaluating from T to infinity gives an elementary rational function U(T) and the logarithmic term exactly
    ρ log L,  L=(ST+i h)/(ST−i h),
with log L interpreted as log(1+i h/(ST))−log(1−i h/(ST)) on the principal physical branch. Apparent poles at h=0 cancel in the total W primitive as in the positive master. Rational leftovers in U(T) integrate in Z rationally in T, and need not be rationalized jointly with S.

## 2. A single nonexact logarithmic derivative

Use dZ=(2S/D)dS, where D=d1' is strictly positive. In the ρ formula all p_n,d0,a1,h are polynomials in S² and all S exponents are odd. Consequently ρ dZ has even rational coefficient in S and its only possible finite poles are S=0 and the two zeros ±S_h of h, where S_h²=d1(Z_h), Z_h is the zero of h when h is genuinely affine. A Laurent expansion at zero or infinity has no S^(−1) term (the differential at infinity has the analogous even coefficient after inversion). At any nonzero ±S_h the residues are opposite. Thus exact rational Hermite reduction in S gives
    ρ dZ = dH(S) + c dlog B(S),    B=(S−S_h)/(S+S_h),
where c=Res_(S=S_h)(ρ dZ); H can be chosen odd rational. The old conic simultaneously rationalizes S,T, so dlog L is rational in that conic parameter.

One integration by parts therefore isolates only
    c · M,   M=∫ log L dlog B
as the weight-two master. The terms H log L and the integrals of U(T)dZ and −H(S)dlog L are elementary (rational functions and logarithms of algebraic arguments). The same M serves every p_n and any linear combination: it depends on old determinant geometry but not the signed numerator. The residue sign depends on the chosen S_h branch, but replacing S_h with −S_h flips both c and M. If h is a nonzero constant there is no ±S_h pole and the result is elementary. If h vanishes identically apply the positive rational beta W master directly; if S_h=0 the colliding pole is at S=0 with even coefficient and no residue, giving the same elementary conclusion.

When a physical interior h=0 occurs with S,T>0, L→1 and log L cancels the simple pole of dlog B, so M is locally regular there. Use simultaneous finite parts for elementary pieces sharing higher rational poles, exactly as in the original W positive master. At physical Z→∞, log L has a bounded limit and dlog B=O(S^(−2))dS, so M converges there. At Z=0 where h=0, the same cancellation proves local integrability. The original positive-axis Fubini/absolute convergence validates the limits of the combined primitive; no isolated divergent term is assigned an independent value.

## 3. Exact optional residue test without sqrt or i

Assume h=h1(Z−Z_h), h1≠0 and d1(Z_h)≠0. Residues are invariant under the local Z↔S map at S_h. Dividing c by the nonzero -i S_h gives the following rational formula, with u=Z−Z_h:
    c/(-i S_h) =
      sum_{n,j} (-1)^n binom(n,j) binom(-17/2,6-j) h1^(2j−29)
      d1(Z_h)^(7−n)
      [u^(28−2j)] p_n(Z_h+u) d0(Z_h+u)^(n−j)
         a1(Z_h+u)^(6−j) (1+d1' u/d1(Z_h))^(15/2−n).
Thus nonzero can be certified in a good finite field by a short exact Taylor sum without adjoining algebraic square roots. No individual p_n or weight is replaced by its magnitude.

As an indefinite conic primitive in a generic geometry, if c≠0 then the isolated master has a nonzero antisymmetric logarithmic symbol: B has nonempty divisor over h=0, while L=1 at those points whenever the old roots there are nonzero. If L is nonconstant, its divisor is elsewhere. Their wedge is therefore nonzero, equivalently the meridian commutator of the weight-two iterated integral around suitable divisor points has the nonzero corresponding (2πi)^2 area. This is a useful logarithmic symbol check in the chosen conic representation. The claim here is only an exact one-master decomposition and, at the checked shapes, a nonzero coefficient in that decomposition. No separate differential-algebraic prohibition of all alternative elementary constructions is asserted, nor any arithmetic nonreducibility of a definite endpoint or the final X,Y period.