# A sufficient native criterion that does not require global log-concavity

This is for the positive fixed-source linked elasticity only. Let
rho(X) be its linked native density, q=rho/(1-X)^2, X∈(0,1),
y=−log X, m(y)=X rho(X), F(y)=∫_0^y m, and Δ>0.
Set B=(1-X)q and V=(1−3X)q+X(1−X)q′. Then
 m′(y)/m(y)=−V(X)/B(X), and
 d_y(m′/m)= X [V′ B−V B′]/B².
The radial curvature need not be negative where V>0: there the
native profile already decreases, and the ratio m/(Δ+F) strictly
decreases automatically.

Sufficient exact conditions:
1. q>0 and V(0)>0>V(1), with positive endpoint profile normalization
   so m∼Cy² at y=0 and m decays like C'e^-y at infinity.
2. At every X∈(0,1) with V(X)≤0, C(X)=V′B−VB′ is strictly negative.

To prove: at any V zero the strict C bound gives V′<0 because B>0.
Opposite endpoints imply exactly one downward zero X*. On y in
(0,−log X*) the logarithmic slope ℓ=m′/m is positive and ℓ′<0.
Set Q=m/(Δ+F), z=ℓ−Q. Since Q′=Q z, z′+Qz=ℓ′<0.
Near y=0, ℓ∼2/y and Q∼Cy²/Δ, so z>0; at y=−log X*,
z=−Q<0. The integrating factor gives precisely one downward z
root, and for larger y one has ℓ<0, hence Q′<0. Thus every positive
submaximal level of Q has the two simple switches required by the
established confluent TP3 pin transfer, yielding one ordinary
maximum for the physical linked elasticity. This does not use
a physical endpoint DG cutoff or any p cover.

This is strictly weaker than all-support radial log concavity. For
example the previously considered large-source scaled shape
s(z)=e^-z(1+2z), with z proportional to X and positive scalar
normalization, has d_logz log s = z(1−2z)/(1+2z). The slope
in y=−log X is positive iff z>1/2, while the second derivative
in log z is z(1−4z−4z²)/(1+2z)², negative for z>1/2,
even though it is positive sufficiently close to z=0.
Thus the obstruction to global curvature does not automatically
obstruct curvature on the activating branch. This is only a check
on the limiting shape, not uniform transfer to finite λ or proof
of an all-source bridge.

A practical certificate on a source strip now covers only (λ,X),
rather than (λ,h) with erfc. It may accept a whole cell by V>0
or by C<0. Products of directed intervals for V,V′,B,B′ are
sufficient; bounded adaptive Bernstein subdivision handles any
loss of resolution. Exact positive Bernstein native rows and the
same rigorously signed factorial tails bound all four quantities.
The V endpoints are checked separately in each source box.
