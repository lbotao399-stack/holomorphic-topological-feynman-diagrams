# Reduced actual spare coefficient B: exact positive series and independent enclosure

This evaluates the reduced coefficient in the physical spare asymptotic
(I_u(\epsilon)=8\pi\sqrt\pi B\epsilon+o(\epsilon)) for canonical fixed
mixed K5 at 2244343341. It is not a full finite-cutoff upper or a new
incumbent for the fixed period. Use the normalized
(d\nu=(2/\pi)P_0^{3/2}P_3^{3/2}P_5 dA) and
(B=\iint e^{-h}d\nu d\nu).

## Exact coordinates and marginals

In the upper half-plane z (ideal endpoints infinity,0,-1) write
(\Re z/\Im z=\sinh v\), (q=\log |z|\), and (x=\tanh v\).
Then
\[
 d\nu=\frac{\sqrt{1-x^2}}{8\pi(\cosh q+x)}dx\,dq,
 \qquad H=\cosh h=
  \frac{\cosh(q-q')-xy}{\sqrt{(1-x^2)(1-y^2)}}.
\]
This follows from (P_0P_3=\operatorname{sech}^2(v)/4),
(P_5=\operatorname{sech}(v)/(2(\cosh q+\tanh v))), and
(dA=\cosh v dv,dq). Two exact marginals are
\[
 d\nu(q)=e^{-|q|}dq/8,\qquad d\nu(x)=\arccos(x)dx/(4\pi).
\]
For the first integrate (sqrt{1-x²}/(c+x)) to get
(\pi(c-\sqrt{c²-1})), c=cosh q, by x=cos(theta) and division of
sin²(theta)/(c+cos(theta)). For the second tangent-half-angle
integration gives
(int_{mathbb R}dq/(\cosh q+x)=2\arccos(x)/\sqrt{1-x²}).
Total mass is 1/4. Since the Fermi metric is (dv²+\cosh²v dq²),
h>=|q-q'|. Integration under the exact q marginal gives the
simple independent upper B<=3/128.

## Exact positive rational-coefficient series

Set (w_k=\operatorname{Cat}(k)/4^k), with k>=0 and sum w_k=2.
Then
\[
 B=\frac1{128\pi^2}\sum_{k,j,\ell\ge0}
 w_k\binom{s+j-1}{j}\binom{s+j+2\ell-1}{2\ell}
 \bigg[\sum_{m\ge0:m+j\,\mathrm{even}}
 B_\mathrm{beta}((m+j+1)/2,(s+3)/2)
 B_\mathrm{beta}(\ell+1/2,(m+s+j+1)/2)\bigg]^2,quad s=2k+1 .
\]
All Beta values are rational (positive half integer, positive
integer arguments). Derivation: (i) e^-h=(1/2)sum w_k H^-s;
(ii) each site denominator expands into
(sum_m(-x)^m\operatorname{sech}^{m+1}q);
(iii) H^-s expands its factor
((1-xy\operatorname{sech}(q-q'))^{-s}) in index j;
(iv) expand the remaining
(operatorname{sech}^{s+j}(q-q')
 =(operatorname{sech}q\operatorname{sech}q')^{s+j}
   (1-\tanh q\tanh q')^{-(s+j)})
in its last argument. Symmetric x,y integrations require both
m+j even and cancel the combined (-1)^{m+m'} sign. Symmetric
q,q' integrations require the last index even, equal to 2ell.
The two sides give identical one-site Beta sums. Each finite
positive partial sum is a rigorous true lower.

For absolute convergence before parity cancellation, reflect x,y
and q,q' separately to absolute values in each expansion variable.
This turns the full absolute majorant into the same reflected
hyperbolic distance kernel (e^{-h^\#}\le1), multiplied by two
site weights dnu# with denominator (cosh q-|x|). Its site
marginal in x is (arccos(-|x|)/(4\pi)\le1/4), hence total mass
<=1/2. This integrable absolute majorant justifies all exchanges.

## Explicit convergence tails

For the outer k tail there is a tighter global bound than the
absolute-series reflection. The original H² density rho of nu
has exact squared mass 15/(1024 pi). In the upper half-plane
\[
 \int \rho^2 dA=\frac1{16\pi^2}
 \int\frac{y^6\,dx\,dy}{(x^2+y^2)^3[(x+1)^2+y^2]^2}.
\]
Feynman combine the denominators with 12 t²(1-t)dt, shift x,
and use the x,y upper half-plane radial integral
(5\pi/[128t(1-t)]), obtained from the polar angular value
5pi/16 and radial value 1/[8t(1-t)]. The t integral proves the
stated L² value. Using 2rho(x)rho(y)<=rho(x)^2+rho(y)^2 and
(int_{\mathbb H^2}H^{-s}dA=2\pi/(s-1)) for s>1 gives
\[
 \tfrac12\sum_{k>K}w_k\iint H^{-(2k+1)}d\nu d\nu
 \le \frac{15}{2048}\frac{2M+4}{3M}w_M,\qquad M=K+1\ge1.
\]
This uses (w_k-w_{k+1}=3w_k/(2k+4)). For each fixed
(s,j,ell) an optional direct inner m-tail enclosure: next admissible
m differs by two; writing A=(m+j+1)/2, D=(s+3)/2, B0=(m+s+j+1)/2,
C=ell+1/2, its ratio is (A/(A+D)\cdot B0/(B0+C)\).
Because D>=2, the tail from its first omitted term T is at most
(A+1)T by telescoping the ratio (A/(A+2)).

For all finite-index tails jointly, choose a fixed compact set
|x|<=1-delta and |q|<=Q, writing r=e^-Q. It suffices to use
rational delta,r in (0,1). The reflected one-site mass outside
is <=delta/2+r/[4(1-r)]; the q tail follows from
(sqrt{1-x²}/[8\pi(\cosh q-1)]) after integrating x and q.
As total reflected mass <=1/2, the entire two-site outside
absolute-series charge is at most the same stated number.
Inside, for k<=K, truncate both m indices at M0, j at J,
ell at L. The normalized geometric m charges are each at most
(1-delta)^(M0+1). For a negative-binomial exponent c and
expansion argument <=a<1, the relative tail beyond degree D0 is
bounded by
\[
 N(c,a,D0;\tau)=\tau^{-(D0+1)}
  [(1-a)/(1-\tau a)]^c,\qquad 1<\tau<1/a.
\]
This follows termwise from tau-power tilting of the normalized
series; monotonicity in a makes the end upper sufficient.
For the j sum use c=2K+1, a=(1-delta)^2, D0=J.
For the last sum use c=2K+1+J, a=((1-r²)/(1+r²))², D0=2L.
Summing those four relative bounds and multiplying by 1/4
(the reflected full positive mass-square cap), then adding
the outside and outer k tails, gives an explicit total signed-
free remainder upper. These estimates prove rigorous convergence
of the exact series under a finite explicit schedule, though not
competitive with the independent cubature below at modest indices.

The standard-library exact partial-sum replay
ht_mixed_K5_mode0_spare_leading_B_positive_series_20261221.py
SHA b93020797983e223ae5d2342fcfe21162ca6e64eadb29e0a592e6efad8559597,
arguments 5 20 32 48, gives B>=.0130897649825132 against the
independent q ceiling .0234375, with no asymptotic extrapolation.

## Independent tighter directed two-site cubature

On each sign q use p=e^(-|q|) and
(d\nu = \sqrt{1-x²}/[4\pi(1+2xp+p²)]dxdp).
Keep x in [-1+delta,1-delta], p in [delta,1], delta=2^-12.
Exact marginals bound each site omission by delta/4+delta/4.
Since e^-h<=1, the positive omitted two-site charge is <=delta/4.
Use dyadic central and geometrically graded endpoint site cells.
For each rectangle retain independently directed total mass and
first hyperboloid moments. The three moments use rational densities
(1/(4 pi D)) times (p+p^-1)/2, (p^-1-p)/2, x (respectively),
D=1+2xp+p²: the hyperboloid components cancel the square root
in the site measure. For the opposite q sign flip only the middle
hyperboloid component. A tensor midpoint remainder for mass and
these moments uses pure second derivatives on each microcell,
computed directly by product differentiation, intersected with
the ordinary interval range. Dyadic coordinates and the sole sqrt
operation are outward padded under IEEE round-to-nearest.

On a site pair compute actual H range with
(H=\cosh(v-w)+\cosh v\cosh w(\cosh(q-q')-1)).
The same-sign q cosh uses ratios of p; opposite-sign uses products.
The mean H is contracted exactly as first moment product
(E[V_0]E[V'_0]\mp E[V_1]E[V'_1]-E[V_2]E[V'_2]). Intersect
its independent enclosure with the H range. The exact e^-h
function of H is decreasing convex, so its value at the directed
mean-upper is a valid lower by Jensen; the affine chord through
the H endpoints at the directed mean-lower is a valid upper.
Take the intersection with simple range bounds. All physical pair
weights then sum positively; two same-sign and two opposite-sign
branches are covered, up to measure-zero q=0.

Source ht_mixed_K5_mode0_spare_leading_B_Fermi_moment_pair_20261221.cpp
SHA 875aaa33975b0dbc24ee24e4e8d4577113e27e8c1404e61a7245cfd6bfc02e45.
Compile g++ -O3 -std=c++17 -fno-fast-math -ffp-contract=off, args 32 4 2 12.
Cold EXIT0 in 3.6s, 72 by 74 site rectangles, 16 microcells each.
  global B [0.01334360168415509,0.013951368544012539]
  physical 8*pi*sqrt(pi)*B [0.59441240669160778,0.62148636846194261]
These are direct numerical outward bounds on the coefficient only;
a quantitative asymptotic remainder is still needed to turn them
into bounds for an arbitrary finite cutoff.
