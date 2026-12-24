# Global weighted HS repair for the actual mode0 separability

Canonical fixed real mixed K5 at Schwinger 2244343341. This is
an exact global trace structure and constructive positive
convergence result, not a numerical period endpoint. It repairs
the arbitrary-density sup-norm limitation in the ordinary
spherical Riesz and Gaussian-feature truncations without assuming
bounded physical site weights.

## Why the natural equal split fails

In the projected disk the true site densities against
(d\sigma=(2/\pi)R² dp) have boundary anchor powers
(s_x=(3/2,1/2,1)), (s_y=(3/2,1,1)), (s_u=(1/2,2,1)),
at (-x,+x,+y), respectively. As used in the verified projected
mode0 solver, xy and yu are full F-pairs and xu is half G.
On a dyadic cap of an ideal anchor a of scale r, take
(1-p\cdot a\asymp r²), tangential coordinate O(r), and R comparable
to r. Haar site mass of the cap is comparable to r^5 and a
site power a_i costs r^(-2a_i). For a common cap of two sites,
(Q=(1-p\cdot p')/2\lesssim r²) and (F\ge(2Q)^{-1}\gtrsim r^{-2}).
The equal-half weighted full pair
(M_{\rho_i^{1/2}}F M_{\rho_j^{1/2}})
therefore has HS square contribution at least a constant on each
dyadic cap when shared s_i+s_j=3. This is the case for xy at the
negative anchor and for yu at the positive anchor. Their uncut
global HS norms diverge. Finite cutoffs grow at least logarithmically
in the square of these norms. This is a genuine critical barrier for
the symmetric weighted HS/Finner shortcut, not just our old
supremum estimate. It does not imply divergence of actual mode0.

## A sufficient two-scale weighted HS criterion

Let an edge kernel L be full F (write sigma=2) or half G
(sigma=1). Let its two independent squared-multiplier densities
have anchor power exponents a_i and b_i, possibly different
at different anchors. Then (L^2\le C Q^{-\sigma}):
for full, F<=1/Q; for half,
(G=(2/\pi)\sqrt{2F}J_0\le\sqrt{F/2}\).
If each anchor has a_i,b_i<5/2, and at every shared anchor
(a_i+b_i<5-\sigma), the edge is globally Hilbert--Schmidt.

Here is an explicit two-scale proof, also giving a truncation rate.
Near a fixed ideal anchor take coordinates (R,t) where t is the
planar tangential component, and write (r\asymp\sqrt{R²+t²}\)
for an anchor-scale dyadic cap. Indeed nearby
(p\cdot a=\sqrt{1-R²-t²}), and
(1-p\cdot a\asymp R²+t²). The area (d\sigma\asymp R³ dR dt).
Other anchor factors are bounded on the patch. For two comparable
scales r,s~r, use the exact identity
(4Q=R²+S²+|p-p'|²\) and retain at least R²+S².
The scaled product area carries weights (R³S³), so the full
two-site kernel square integral on these caps is
(O(r^{10-2(a_i+b_i)-2\sigma})). The dimensionless integral
is finite even at R=S=0, since
(R³S³/(R²+S²)^\sigma\) is bounded on the unit box for sigma<=2.
For separated scales r<<s, the (R,t) coordinates differ by
order s; then Q is at least a constant times s² and the square
edge bound is (O(r^{5-2a_i}s^{5-2b_i-2\sigma})).
Sum the smaller scales geometrically using individual
a_i<5/2, then the larger scale using the strict shared margin.
The other scale order is the same. Distinct ideal caps are
separated, and one-site mass is finite by the individual
powers. Away from all narrow ideal caps, both squared weights
are bounded and the unweighted HS norm is finite from the
explicit Riesz eigenspectrum (or the same local integral).
At a cap boundary without a potential common anchor singularity
one may shrink the cap once so the remaining weights are bounded.
This proves the criterion without using a global density sup.

## Explicit integrable split and quantitative global approximation

A site multiplication distributed over its two incident
edges recombines in the actual trace. For instance choose
[
 A_{xy}=M_{\rho_x^{1/5}} F M_{\rho_y^{3/5}},\quad
 A_{yu}=M_{\rho_y^{2/5}} F M_{\rho_u^{2/5}},\quad
 A_{ux}=M_{\rho_u^{3/5}} G M_{\rho_x^{4/5}} .
]
On xy the squared-multiplier powers at the negative anchor
sum (3/5+9/5=12/5); on yu at the positive anchor they
sum (4/5+8/5=12/5). The other common-anchor sums are smaller.
On xu the maximum common-anchor sum is 16/5 at the positive
anchor (half edge criterion 4). The largest individual
squared-multiplier power is 12/5<5/2.
Thus all three are globally HS. Their trace is the desired
mode0 integral up to its fixed physical multiplier. Equality
can first be shown on compact site restrictions and then by
HS convergence plus monotone convergence of the physical
positive kernels; no unjustified trace of an unbounded site
multiplication operator is required.

For either the positive Neumann cutoff K or the Gaussian-Laplace
time cutoff T, the defect of each ordinary edge is at most
its exact kernel times (e^{-cN|z-z'|²}), where N=K or T,
with an absolute c>0; half edges obey the same inequality.
For Neumann, every omitted degree has this factor since
(1-(A+B\cos\theta)\ge D=|z-z'|²/4);
for the time cutoff use e^(-2TD), and for the half Gamma weight
also use ((t+T)^{-1/2}\le t^{-1/2}). For compact features
Gaussian truncation can be added separately via the uniform
relative chi-square tail.

On comparable cap scales insert that squared-defect Gaussian
in the preceding estimate. For fixed (R,t), the integral in
(S,t') over its O(r) box now supplies at most
(C\min(r²,N^{-1})), since
(|z-z'|²\ge (R-S)²+(t-t')²).
Replacing (R³S³/(R²+S²)^\sigma\) by its upper
(C r^{6-2\sigma}) gives cap HS-square defect
[
 O\big(r^{m}\min(1,(Nr²)^{-1})\big),\qquad
 m=10-2(a_i+b_i)-2\sigma.
]
For separated scales the earlier bound additionally carries
(e^{-cNs²}); summing smaller scales gives the same
net O(N^(-m/2)) when m<2. Comparable-scale geometric summation gives
O(N^(-m/2)) for m<2, O(N^-1 log N) at m=2, and O(N^-1)
for m>2. Distinct caps contribute exponentially, and in the
bounded-weight complement the same coordinate Gaussian gives
O(N^-1) for the HS-square (the local filtered
(R³S³/(R²+S²)^\sigma) is bounded).
For the explicit split above the minimum m of the full edges
is 6/5, and of the half edge 8/5. Thus the two full weighted
HS errors are O(N^-3/10), and the half error O(N^-2/5).
Trace telescoping with the other globally HS operators implies
a global quantitative O(N^-3/10) mode0 approximation error
for these positive truncations. The hidden constants depend
on fixed normalized site profiles; no practical small-N
criterion is inferred.

This gives both sides of the mechanism: the symmetric weighted
whole-pair method genuinely encounters an ideal-anchor divergence,
while the asymmetric split restores a global weighted trace and
convergence for exact separable approximants. It does not imply
that the signed finite-rank truncation of the common spherical
eigenbasis has the same weighted rate: the proof uses the
positive pointwise exponential defect, unavailable for a
raw signed spectral cutoff.
