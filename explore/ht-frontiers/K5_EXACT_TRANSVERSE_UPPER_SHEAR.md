# Uniform finite upper shear cutoff 360 from the exact transverse representative

For every true right-isosceles source with r∈[.418,.52], **all finite placements with |λ|≥360 are strictly negative**, improving the [earlier finite-quotient cutoff](K5_FINITE_POLAR_QUOTIENT_AND_TIES.md) 2·10^9. This is pointwise in placement and not a full-Haar assertion. Together with independently proved [central shear exclusion](K5_RIGHT_GLOBAL_POINTWISE_QUOTIENT_NO_GO.md) |λ|≤3, any positive placement in that radius band must lie in 3<|λ|<360 (and avoid the independently excluded near-tie strips). No claim on the remaining interval. No executed angular nodes or Haar atlas.

## Exact transverse representative, not merely small-boost exterior limit

For any placement first apply an axial boost to set the apex projected coordinate l0=0, changing no other relative l differences and no marked weights after omitting shared positive carrier. The apex is now X0′=(cosh h0,0,sinh h0). The transverse boost B(h0) of the canonical origin to this apex leaves axial X1 unchanged. Then B(h0)^−1 g′ fixes the canonical origin and hence is a spatial input rotation. Thus each finite placement is exactly equivalent for score sign to an input rotation followed by a purely transverse boost (the z=i choice), with v=e^(−|h0|). A sign reversal of transverse orientation changes no relevant inequalities. In the finite null quotient λ satisfies |λ|=2 sinh |h0|=v^(-1)−v, so v<1/|λ| for λ nonzero. This is a finite geometric identity, separate from generic nonpolar limits.

In that transverse representative define signed Cayley imaginary b_i, Q_i=|Cayley|², U_i=1/Re Cayley. Then l0=0 and
    l_i=atanh(2v b_i/(1+v² Q_i)),
    K_i=(1+v² Q_i)²−4v² b_i²,
    W_i=(2v)^(-1/2) w_i K_i^(1/4),
where after dividing by β(H) the leading weights w0=1, w_tip=β(R) sqrt(U_tip)/β(H)=k sqrt(1+T c_tip), |c_tip|≤1, k≤1, T=tanh R. The sign is computed without common (2v)^(-1/2) and positive carrier. For r≤.52, T<.82, w_tip<sqrt(1.82)<1.35, Q_i≤[(1+r)/(1−r)]²≤(19/6)²<10.2, and |b_i|≤sinh R<1.43 (maximize T sinφ/(1−T cosφ)). For v≤.01,
    |K_i^(1/4)−1|≤5.1 v², |l_i|≤2.87v.
Upper K bound from sqrt(1+10.2v²)≤1+5.1v²; lower K≥1−9v²≥(1−3v²)^4 here. For l use atanh x≤x/(1−x²) and 2|b_i|<2.86. Therefore w′=w K^(1/4) obeys w′0≤1.001, w′tip≤1.36.

## Use exact actual tilts in the fixed-weight negative quadratic

Set L=l_L²+l_F². For fixed leading weights w, the exact quadratic of the score evaluated on **actual** l values, rather than replacing them by generic first-order b_i, is
    quad=Σ w_i q_i(l), q_i=X_i²/2−5Y_i²/8.
From determinant dispersion proof [the exact dispersion criterion](K5_RIGHT_GENERIC_SMALL_BOOST_THRESHOLD.md), normalized weight matrix of −2 quad has trace 2 and determinant Δ/4, where Δ≥16·37741093/150000000000 for this radius range. Thus quad≤−m L for m=37741093/150000000000. This is true for any l differences, so finite tilt displacement does not incur an approximation error.

For errors, q_apex has spectral norm 5/4 as quadratic form in (l_L,l_F), and each q_tip norm sqrt5/4<.56 (its matrix diagonals ±.5, cross coefficient −.5). Hence replacing w with w′ changes the quadratic by at most
    5.1[5/4+2(1.35)(.56)] v² L.

For each exact signed score S_i=cosh X cosh Y−cosh(3Y/2), positive remainder S_i−q_i≤.088(X²+Y²)²: use cosh x≤1+x²/2+x^4/20 when |x|≤.06 and lower quadratic for cosh(3Y/2), then expand product. With |l_i|≤2.87v and v≤.01, |X|,|Y|≤.0574 and X²+Y²<.007, so bound coefficient 7/80+(X²+Y²)/160+(X²+Y²)²/6400<.088 holds. Apex X²+Y²≤2L (orthogonal symmetric/antisymmetric coordinates); each tip X²+Y²≤(7/4)L by |l_L l_F|≤L/2. Therefore weighted positive cosh remainder ≤.088[4(1.001)+2(49/16)(1.36)]L². Since L≤2(2.87)² v², total error coefficient in v² L is
    5.1[5/4+2(1.35)(.56)] + .088[4(1.001)+2(49/16)(1.36)]·2(2.87)²
    =31.9667307296... <32.
Thus signed score ≤(−m+32v²)L. For |λ|≥360, 32v²<32/360²<m exactly. L>0 since otherwise the three true vertices lie on one transverse geodesic, impossible for a nondegenerate right triangle. This proves strict sign.

Exact check of the principal arithmetic:
```python
from fractions import Fraction as F
E=F(51,10)*(F(5,4)+2*F(27,20)*F(14,25))
C=F(11,125)*(4*F(1001,1000)+2*F(49,16)*F(34,25))*2*F(287,100)**2
assert E+C<32
assert F(32,360**2)<F(37741093,150000000000)
assert F(91,50)<F(27,20)**2
assert (1+F(51,10)*F(1,100)**2)*F(27,20)<F(34,25)
assert F(286,100)/(1-F(286,100)**2/F(10000))<F(287,100)
assert F(7,80)+F(7,1000)/160+F(7,1000)**2/6400 < F(11,125)
```
