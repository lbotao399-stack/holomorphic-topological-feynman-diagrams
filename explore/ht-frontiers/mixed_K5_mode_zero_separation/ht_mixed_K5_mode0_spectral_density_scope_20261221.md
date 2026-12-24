# Exact projected site densities and the generic spectral-norm bottleneck

Same canonical real fixed mixed K5 mode0 and projected disk
as the Riesz/feature notes. This is a limitation of a specific
generic sup-norm error recipe, not an impossibility theorem for
weighted spectral approximation or the fixed period.

Write x=2t/(1+t²), y=(1-t²)2v/[(1+t²)(1+v²)], and
(R=(1-t²)(1-v²)/[(1+t²)(1+v²)]\) in the exact B52 chart.
The three site profiles indexed by (p,q)=(3,1),(3,2),(1,4)
have notably simple densities relative to disk projected Haar
(d\sigma=(2/\pi)R² dxdy):
[
 \rho_{p,q}(x,y)=
 \frac{2^{-1-(p+q)/2}}{(1+x)^{p/2}(1-x)^{q/2}(1-y)}.
]
To verify this directly from the existing t,v site weight,
put T=1+t²,V=1+v²,e=(1-v²)/V,c=(1-t²)/T. The mixed denominator
((1-v)^2+t^2(1+v)^2=(1-y)TV), and Jacobian
(partial(x,y)/partial(t,v)=4c² e/(TV)). Thus
(d\sigma=(8/\pi)c^4 e^3/(TV)\,dt\,dv).
The raw site weight is
(4/(\pi 2^{(p+q)/2})\) times
((1-t)^{4-q}(1+t)^{4-p} e^3/[(1-y)TV]\)
times (T^{-k}), k=2 for p+q=4 and k=3/2 for p+q=5.
Dividing gives the formula, using
((1\pm t)^2/T=1\pm x) and 4-k-(p+q)/2=0.
Thus all high-degree site matrix entries are weighted disk moments
against explicit boundary anchor powers, without lengthy chart jets.

Near any single anchor, in normal coordinate z=1-p dot a,
the tangential width of the disk scales as sqrt(z), and
the integrated projected Haar density normal marginal
is a constant times z^(3/2)dz up to bounded factors.
Hence if the local anchor exponent is sigma>0, the density
has exactly the L^q threshold q sigma<5/2 (including
log divergence at equality). For the two retained profiles
the maximal exponent is 3/2 and threshold q<5/3; for the
spare it is 2 and threshold q<5/4. In particular none of the
three is in uncut L²(d sigma). A naive use of Hilbert--Schmidt
bounds with unbounded site multiplication cannot prove a global
spectral truncation error.

Even after the exact modest cutoffs Rx,Ry>=1/128, Ru>=1/2000,
the global sup-norm compact trace certificate is formally valid but
uncompetitive. Evaluate these densities along each worst anchor
with R equal to the corresponding threshold h, using
(1-\sqrt{1-h²}=h²/(1+\sqrt{1-h²})). Their respective sup bounds
must be at least
(2^{-3}h_x^{-3},\ 2^{-7/2}h_y^{-3},\ 2^{-7/2}h_u^{-4}\).
Their product is therefore at least
(2^{-10}128^6 2000^4>6.8\cdot10^{22}\).
The generic trace error proof multiplies this C_x C_y C_u by
a pure spectral tail bound of order L^-2 and by ordinary
operator/Hilbert--Schmidt constants (and then the physical
normalization). At these cutoffs its displayed sufficient
degree condition for .05 physical error is astronomically
large, regardless of how accurately one computes the finite
site moments. This is a quantitative reason to seek a
weighted trace estimate, positive feature truncation tied
to actual shape measures, or geometric boundary/central
blocks rather than applying an all-compact global sup cap.
It is explicitly not a lower bound on the true error or on
what a better spectral method can achieve.
