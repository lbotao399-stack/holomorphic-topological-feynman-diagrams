# Exact first mixed-to-reference correction in the named multi-ear family

> **Normalization audit:** Absolute prefactors of articulated assemblies are provisional pending a comparison between the original real Schwinger measure and the closed surrogate. Relative ratios and standalone blocks are separate. See the [index notice](../../../HT_EXACT_REDUCTIONS.md).


For the fixed reference local sources and the named physical D/N family from MULTI_EAR_NAMED_PHYSICAL_FAMILY.md, let r_k=M_k/E_k be the oriented mixed-to-reference ratio of its central marked K4, positive in the common gauge. Its sharp asymptotic is

    r_k = 1/2 − 6/(5k) + o(1/k).

The named normalized **localized physical magnitude** is exactly R_k(1+2r_k)/(9·6^k). Its relative factor against the signed reference part is therefore 2−12/(5k)+o(1/k), and in particular

    |K_named,k| ~ 5/[6^k k² (k+3)!].

No uniform statement in finite tent width, and no first correction of the separate reference ratio R_k beyond its known leading asymptotic, is claimed. The leading mixed deficit is a heavy-tail effect at a core boundary, not a Taylor coefficient of an ordinary first core moment.

## Core tail with both B corners controlled

Use the compact deleted-core probability ν from RANK11_NAMED_MIXED_REDUCTION.md, the same for every k. In that note's endpoint Schur complement use r0=x/C and Z=z/C, so r0∈(0,1) is the ordinary left fraction and Z≥0 the normalized mixed Schur parameter. Put B+D0=1 and write l,m for the two local terminal fractions, m_bar=B l+D0 m, w=1−m_bar, and η=B(1−l)/w. Let P=BD0, and U∈(0,1) the independent Beta(3/2,1) bridge-transform variable. Then Z=P l m U/[w(1−w)] exactly. Indeed the f reparametrization gives f/(P+f)=(v/A)U/[1−(1−v/A)U] and C=v/[1−(1−v/A)U], with A=w(1−w); their ratio yields this identity. Passive interchange preserves the probability and Z and sends r0↔1−r0, so Eν[r0 f(Z)]=(1/2)Eν[f(Z)] for bounded f.

The exact joint density in B,w,η (excluding the independent U) is

    w^(-1/2) sqrt[η(1−η) l m]
          / [π sqrt P · (η l+(1−η)m) · (1−w)^(3/2)],

on 0<l,m<1 with l=1−wη/B, m=1−w(1−η)/D0. This follows from Jacobian w/P and v=w[η l+(1−η)m]. If Z>L then Z≤m_bar/[4(1−m_bar)] implies w<1/(1+4L); also Z≤P/[w(1−w)] implies w≤2P/L for L≥1. Thus substitute σ=Lw/P and extend the transformed integration by a zero indicator outside its domain. The factor sqrt P cancels exactly in sqrt L times its density measure. Weighted AM–GM gives

    sqrt[η(1−η) l m] / [η l+(1−η)m] ≤ 1/2.

It supplies a uniform integrable bound const·σ^(-1/2) on 0<σ<2, simultaneously at B→0 or 1, η→0 or 1, and including all U. At fixed interior B,η and fixed U we have l,m→1 and Z/L→U/σ. Dominated convergence therefore gives

    lim_{L→∞} sqrt L · Pν(Z>L)
       = (2/π) ∫_0^1 sqrt[η(1−η)] dη · E sqrt U = 3/16.

The same bound gives Pν(Z>L)≤const/√L globally. This tail in particular makes the ordinary first moment of Z infinite.

## Negative Schur correction and a uniform replacement bound

Divide all endpoint conductances by C, and write a=A/T, p=P_k/T, q=Q_k/T using the gamma variables of MULTI_EAR_ASYMPTOTIC_SOURCE_ROBUSTNESS.md. At fixed ear variables set

    e=(a+1)(1/p+1/q)+4a/(pq),
    v0=4(1−r0)(r0−a)/(pq),     d=(a+1)/q.

The exact Schur ratio from the previous named mixed reduction takes the form

    F_M/r0 = sqrt[(1+e)/(1+e+v0)]
              · [1+(4Z/p)(1+d)/(1+e+v0)]^(-3/2).

The potentially negative v0 poses no problem: 1+e+v0=N/(pq)≥1 by the positive expression for N, and 1+e≥1. The prefactor differs from one by at most |v0| (subtract the squares and divide by a denominator at least one). For the second factor, put b=(1+d)/(1+e+v0)>0. The function x↦(1+L exp x)^(-3/2) has derivative bounded by 3/2 uniformly in L≥0 and x∈R, so replacing b by one costs at most (3/2)|log b|≤(3/2)(d+e+|v0|). Since r0≤1 and |v0|≤4(a+1)/(pq), the entire replacement error is bounded uniformly in the core, including large Z, by

    const · [(a+1)(1/p+1/q)+(a+1)/(pq)].

The main term averaged over the core is (1/2)(1−H(p)), where H(p)=Eν[1−(1+4Z/p)^(-3/2)]. The exact tail proof and positive layer integration give

    lim_{p→∞} sqrt p H(p)
      =(3/16)∫_0∞ 6(1+4u)^(-5/2) u^(-1/2) du = 3/4,
    sup_{p>0} sqrt p H(p) < ∞.

Indeed substitute the survival probability P(Z>pu) into the integral of the kernel derivative. The uniform tail bound times the derivative is integrable at both endpoints. This is where the ordinary first-order expansion in Z would fail.

## Weighted stable limit

Put X_k=P_k/k², Y_k=Q_k/k², and recall their joint independent stable limit (L_1,L_2), with Laplace transform exp(−sqrt s) for each coordinate. A,T are independent of these pairs and E k² G_k tends to 15/4. All fixed positive mixed inverse moments of (X_k,Y_k) are bounded uniformly for sufficiently large k. To extend the previous inverse-moment proof to arbitrary fixed exponents α,β, use the same bound F(s/k²,w/k²)^k≤(1+sqrt(s)/k)^(-k/2)(1+sqrt(w)/k)^(-k/2) and then fix an integer k0>4 max(α,β) in the Laplace integrals. This provides the required integrable product cutoff. In particular k²G_k≤2sqrt(AT)/sqrt(X_kY_k), and the two error factors (a+1)/p=(A+T)/(k²X_k) and (a+1)/(pq)=T(A+T)/(k^4 X_kY_k) have weighted expectations O(k^-2) and O(k^-4), respectively; the term with q is symmetric. Thus the uniform replacement discrepancy in r_k is O(k^-2).

Now p=k²X_k/T tends to infinity in probability and

    k H(p) = sqrt(T/X_k) · [sqrt p H(p)].

The bracket tends in probability to 3/4 and is bounded. The product with k²G_k is uniformly integrable by a higher inverse moment and gamma moments. Joint stable convergence, independence of A,T, and this domination therefore give

    lim k(1/2−r_k)
      = (3/8) · [E T / E sqrt T] · [E L_1^-1 / E L_1^-1/2]
      = (3/8) · [16/(5 sqrt π)] · sqrt π
      = 6/5.

The stable inverse identity used here is E L^-α=2 Γ(2α)/Γ(α), obtained directly from its Laplace transform. This proves the first correction with its sign. The exact algebra and all constants are reproduced by check_multi_ear_mixed_asymptotic.py; no numerical large-k fitting is used.
