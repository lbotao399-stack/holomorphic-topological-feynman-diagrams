# Five-terminal actual height-tree cut: exact shape sign tests and universal nonvanishing

The connected tree has integrated vertices A, B_r, B_t, B_s and fixed terminals x,y,r,t,s, with edges x–A, y–A and A–B_P–P for P=r,t,s. The four unmoved terminals have equal real coordinate zero and unit-circle holomorphic coordinates; s has holomorphic coordinate zero and real height H. This note concerns the term with one power of each outward path source and its physical height discontinuity, not the full unspecialized graph. In the normalized height variable ℓ=1/(1+H²), h>0 is the spectral variable on the cut ℓ=−h. Fixed angular, heat-kernel, and orientation factors are removed as stated below.

For four distinct unmoved unit-circle pins, use normalized Dirichlet parameters \(\alpha=(3/2,3/2,1/2,1/2)\) in order (two direct pins, two unmoved path pins), total 4. Let \(\mu\) be the probability law of \(Q=1-|\sum_i t_i z_i|^2=\sum_{i<j}L_{ij}t_i t_j\), where \(L_{ij}=|z_i-z_j|^2\). Actual shape-dependent leading cut coefficient at h→0 is \(3/4\) times positive Dirichlet mass times
\[
S=\mathbb E_\mu[f(Q)],\qquad f(q)=3\sqrt q-q^{-1/2}.
\]
The prefactor H/graph orientation has already been separated in the definition of this signed scalar. \(Q\in(0,1]\) a.e.; \(f'>0,f''<0\). For \(\kappa=\min L_{ij}/2>0\), use \(Q\ge\kappa(1-\max t_i)\), because \(2\sum_{i<j} t_i t_j=1-\sum t_i^2\ge1-\max t_i\). The Dirichlet marginals imply \(\Pr(Q\le z)=O(z^{5/2})\) as \(z\downarrow0\), so integrability is automatic. Shape-analyticity locally away from coincidences follows by comparing complex perturbations of Q to Q itself, uniformly on the simplex with these bounds.

## Exact signs in broad families

- Jensen gives strict S<0 whenever \(\mathbb E Q=\sum_{i<j}\alpha_i\alpha_jL_{ij}/20\le1/3\), since Q is nonconstant. Another negative condition: the four pins lie on an arc of width at most \(2\arcsin(1/\sqrt3)\); the real part of their barycenter in the arc bisector direction is at least \(\cos(\Delta/2)\), and Q≤1/3 pointwise.
- Partition the pins into two groups of total Dirichlet shapes \(\alpha',\beta'>1/2\). If all cross squared chords are ≥L, then \(Q\ge L U(1-U)\) with \(U\sim\mathrm{Beta}(\alpha',\beta')\). Hence S is positive when \(L>4/[(\alpha'-1/2)(\beta'-1/2)]\). This is exact from the ratio \(B(\alpha'-1/2,\beta'-1/2)/B(\alpha'+1/2,\beta'+1/2)=12/[(\alpha'-1/2)(\beta'-1/2)]\). In particular for two mixed clusters (shape 2+2), \(S\ge(27L-48)\pi/(64\sqrt L)\); for directs vs paths (3+1), threshold 16/5.
- Every centrally symmetric four-pin configuration is positive. Group into opposite pairs and let c be the cosine of their relative angle. In terms of differences u,v within each antipodal pair, \(Q_c=1-u^2-v^2-2cuv\) is affine in c. Thus S(c) lies above the chord between endpoint S(−1) and S(1), by pointwise concavity and integrable endpoint formulas. Endpoints have two coalescent groups and Q=4U(1−U). For opposite direct/path in each pair the endpoint shapes are (3,1) and (2,2), giving exactly 9π/64 and 15π/32 respectively. If directs make one antipodal pair, both endpoint shapes are (2,2). These beta values follow from \([6B(\alpha'+1/2,\beta'+1/2)-B(\alpha'-1/2,\beta'-1/2)/2]/B(\alpha',\beta')\).
- Explicit unique transverse zero within a genuine physical family: put x,r,y,t at angles \(\tau(0,\pi/12,11\pi/12,\pi)\), \(0<\tau\le1\). Near τ=0 the arc criterion gives negative. At τ=1 the partition (x,r)/(y,t) has minimum cross squared chord \(2+\sqrt3>16/9\), giving positive. Every pair chord increases with τ and at least one has positive derivative. Direct differentiation under the integral gives S′>0 throughout (0,1): locally \(\partial_\tau Q=O(Q)\) at simplex corners and \(f'(Q)\partial_\tau Q=O(Q^{-1/2})\). Thus precisely one transverse leading-sign zero.

## Certified arbitrary-shape sign intervals

Put \(a_n=\binom{2n}{n}/4^n\). Expanding in s=1−Q gives an exact convergent monotone series
\[
S=2-\sum_{n\ge1}\frac{(2n+2)a_n}{2n-1}\mathbb E[(1-Q)^n].
\]
The moments are finite exact Dirichlet polynomial evaluations; for algebraic squared chords these are algebraic numbers. A simple explicit error bound for truncation after \(N\), with \(\kappa N\ge1\), is \(128\kappa^{-5/2}/N^2\). Indeed \(E[(1-Q)^n]\le\sum_i E\exp[-\kappa n(1-t_i)]\le64(\kappa n)^{-5/2}\). For complement shape 5/2 the other beta factor is ≤1; for complement 7/2 split its integral at 1/2, bound the first other beta factor by √2 and the second exponential tail by e^(−κn/2). The crude constant 64 follows even from √π>1, √2<3/2 and e>2. The elementary ratio proof gives \(a_n\le(n+1)^{-1/2}\) and multiplier ≤4; use \(\sum_{n>N}n^{-3}\le1/(2N^2)\). Thus intervals decide the sign for every nonzero S, while the zero locus is not asserted to have a single global component.

## Stronger: every distinct physical shape gives some nonzero actual cut

Even at S=0, the whole actual cut cannot vanish. Exact combination of the three Wick density derivatives, at a fixed positive q, gives
\[
\frac{C(h)}{\sqrt h}=-\frac{\mathrm{mass}}4\,
  \mathbb E\!\left[\frac{P(h,Q)}{\sqrt Q(1+hQ)^{9/2}}\right],
\]
where
\[
P(h,q)=3-9q+h(12q-38q^2)+h^2(15q-55q^2+6q^3)+h^3(-20q^2+6q^3).
\]
This rational identity follows by differentiating \(h^{-1/2}q^{-1/2}(1+hq)^{-5/2}\), \(3h^{1/2}q^{-1/2}(hq-1)(1+hq)^{-5/2}\), and \(-h^{5/2}q^{1/2}(1+hq)^{-5/2}\) as in the established Stieltjes formula. Let \(A_n=(-1)^n(9/2)_n/n!\), with negative-index coefficients zero, and \(m_n=E[Q^{n-1/2}]\). Vanishing at order n determines \(m_{n+1}\) from lower moments, since its coefficient is
\[
-9A_n-38A_{n-1}+6A_{n-2}
=A_n\frac{35(4n^2+4n-9)}{4(n+7/2)(n+5/2)}\neq0.
\]
The uniform probability law on q∈[0,1] gives an exact null sequence: set q=u², then
\[
\frac{P(h,u^2)}{(1+hu^2)^{9/2}}
=\partial_u\!\left[
\frac{u(1-u^2)(3+(5h^2+10h)u^2+2h^2u^4)}{(1+hu^2)^{7/2}}
\right],
\]
whose endpoints vanish, while dq/√q=2du. If all Taylor coefficients vanished, triangular moment uniqueness would give \(m_n=m_0/(2n+1)\) for all n. Hausdorff moment determinacy (density of polynomials on [0,1]) would then give \(q^{-1/2}\mu(dq)=(m_0/2)q^{-1/2}dq\), hence \(\mu\) uniform by normalization. But the actual \(\Pr(Q\le z)=O(z^{5/2})\) excludes the uniform law. Therefore at any leading-sign zero some higher actual small-h coefficient is nonzero. This is a universal nonvanishing statement for the signed physical spectral density, not a proof of scalar rank or numerical transcendence.