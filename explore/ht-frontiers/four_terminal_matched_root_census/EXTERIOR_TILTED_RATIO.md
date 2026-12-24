# Tilted-weight exterior improvement: no real roots for b≥10/3 near t=1
There is a common t_*<1 such that for all finite b≥10/3 and t_*<t<1 the actual physical four-terminal amplitude is negative for every real phase. This improves the prior coefficientwise cutoff b≥35/(25−4√15) by treating the positive original phase through a tilt. It is a sufficient region, not an optimal threshold claim. Uniformity throughout enlarged z=1/b≤3/10 is obtained with newly chosen, not recycled numerical t_*.

## Positive phases with tilted x density
At boundary k=1/2 let q=(1+z)/2≤13/20, u=qx. For each fixed Schwinger s and phase ξ≥0 set w=ξs. The pinned integrand for −H, up to positive common factors, is the weight
x^(3/2)(1−x)^(1/2)(1−qx)^−3/2 e^(wx)
times P=a(u)+b(u)wx+c(u)(wx)², where a=(35u²−60u+24)/4, b=(1−u)(6−7u)>0, c=(1−u)²≥0. This uses exactly the previous k=1/2 pinned coefficients; unlike the older proof, a can have either sign over x.

If w≥1/8, a can be negative only when x>9/10 since a is decreasing and a(0.9·13/20)>0. Also a≥−17/320, b≥203/400. At such x the helper bxw≥(203/400)(9/10)(1/8)>17/320, so P>0, and if a≥0 its nonnegative helpers already suffice (strict away from endpoints). If 0≤w≤1/8, use the tilted probability with the displayed weight and mean h. Integration of (x(1−x)weight)' gives 4h=5/2+(3q/2)E[x(1−x)/(1−qx)]+w E[x(1−x)]. The first quotient ≤2/5 by discriminant and the second ≤1/4. Hence h≤5/8+(3q/8)(2/5)+1/128, and convex decreasing a satisfies E a(qx)≥a(qh)>0 by exact rational guard at q=13/20. Thus every fixed w integral is positive, proving strict H<0 for nonnegative phase at limiting k.

## Negative phases with a sharpened S-tilt
Use the [exact integrated s formula established in the exterior proof](EXTERIOR_NO_REAL_ROOTS.md) for S=−ξ>0, Y=Sx:
S(−H)/(F/π)=∫W0 [L(qx)(1−e^−Y)+c e^−Y Y(R−Y)]dx,
where W0=x^(1/2)(1−x)^(1/2)(1−qx)^−3/2, L=(15u²−24u+8)/4, c=(1−u)², R=5−1/(1−u)≥15/7>2. Let E_S use W_S=W0(1−e^−Sx) and h=E_S x. For 0<S≤2 the helper term is nonnegative (Y≤2<R). The earlier coarse identity gives h≤5/8+(3q/8)(2/5)≤289/400, so Jensen E_S L≥L(3757/8000)=476347/51200000>0.

For S≥2 sharpen the exact mean identity
2h−1=q E_S[x(1−x)/(1−qx)]+(2/3)E_S[x(1−x) S/(e^(Sx)−1)].
From exp z≥1+z+z²/2 get Sx/(e^(Sx)−1)≤1/(1+Sx/2)≤1/(1+x). Write the latter times (1−x) as (1−x)−x(1−x)/(1+x). Then
(8/3)h≤5/3+E_S[x(1−x)(q/(1−qx)−2/(3(1+x)))]≤5/3+7/40.
The last exact polynomial gate is monotone in q and at q=13/20 reduces to positivity of (2600x³−2913x²+187x+420)/800 after clearing the positive denominator 3(1+x)(1−qx). Four equal x-slabs certify it by Bernstein. Thus h≤221/320 and E_S L≥L(2873/6400)>1/24 with margin 2023481/98304000.

The pointwise helper penalty bound c e^−Y Y(R−Y)≥−(1−e^−Y)/24 from the prior exterior proof extends to this box: trivial for Y≤2; on [2,9/2] use c(Y−R)=w²(Y−5)+w≤1/[4(5−Y)] with w=1−u and add one exact rational exp interval [2,9/4] to the existing guards; on Y≥9/2 use maximum at w=1 and the previous exact quadratic exponential bound. Hence the S≥2 case is strictly negative for H as well. Both ranges give −H≥c0/(1+S) uniformly using the W_S mass on x∈[1/4,1/2].

## Uniform physical (k<1/2) transfer
At z∈[0,3/10], the pinned angular q is bounded away from one. Nonnegative compact phase signs transfer from k=1/2 by compactness and the earlier uniform far-right asymptotic coefficients remain strictly negative with uniformly positive magnitudes (z stays away from 1). Negative phases transfer by the already proved exact constant-pair cancellation and angular perturbation difference O((1−2k)/S) for S≥1, with ordinary compact O(1−2k) below. These bounds were proved from polynomial identities and a compact q<1, not tied to the earlier z limit; choose a new common t_* for this larger closed box. Thus strict sign persists on the whole real axis. No sign conclusion beyond q≤13/20.


Replay the exact rational guards with `python check_exterior_tilted_ratio.py`. The pinned polynomial factorizations and analytic transfer estimates are as in [the earlier exterior proof](EXTERIOR_NO_REAL_ROOTS.md).
