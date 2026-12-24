# Sharper complete fixed mixed K5 higher-mode tail by Finner and exact L² stars

Canonical real fixed mixed K5 at 2244343341. This bounds the actual
entire positive angular mode tail from N upward (no cutoff in any
site and no deformed-tube implication). It does not by itself alter
the fixed P+Q bracket; the previous full angular correction must be
replaced by a genuinely matched low-mode complement before use.

The established, positive angular inequality
(J_{\ge N}(m,n)\le n^N/(2N+1)) holds in the physical cone.
After the verified Poisson transfer, discard its residual F_xF_y<=1.
The three distance decay rates are (a_{xy}=N+1,a_{xu}=a_{yu}=N).
Use the actual positive balanced measures (W_i dA), with
(W_x=W_y=(2/\pi)P_0^{9/8}P_3^{9/8}P_5) and
(W_u=(2/\pi)P_0^{5/4}P_3^{5/4}P_5).

For any three nonnegative pair kernels the product integral under
three independent site measures is at most the product of the three
pair L² norms. This is conditional Cauchy on u, followed by Cauchy
under the joint x,y law, and uses no pair independence. For rate a,
[
 \iint W_i(x)W_j(y)e^{-2a h_{xy}}dA_xdA_y
 \le \|W_i\|_2\|W_j\|_2\frac{2\pi}{4a^2-1}.
]
Indeed Cauchy under kernel-weighted product area gives two factors
(int W_i^2) and (int W_j^2), each times the same invariant ball
integral. The elementary hyperbolic volume element
(2\pi\sinh(h)dh) gives the displayed prefactor for 2a>1.
Thus for N>=1 the entire physical tail is no greater than
[
 \frac{128\sqrt\pi}{2N+1}\|W_x\|_2^2\|W_u\|_2
 \left[\frac{2\pi}{4(N+1)^2-1}
       \left(\frac{2\pi}{4N^2-1}\right)^2\right]^{1/2}.
]

## Exact single-site norms

For the ideal anchors infinity,0,-1 in upper-half-plane coordinates,
(P_0=y/2,P_3=y/(2|z|²),P_5=y/|z+1|²).
With total S=p+q+r the positive star integral is
[
 \int P_0^pP_3^qP_5^r dA=
 \frac{\sqrt\pi}{2^{p+q+1}}
 \frac{\Gamma((S-1)/2)\Gamma(S/2-p)\Gamma(S/2-q)\Gamma(S/2-r)}
      {\Gamma(p)\Gamma(q)\Gamma(r)}.
]
For the positive exponents used here this follows by combining
the two upper-half-plane denominators with a beta parameter,
shifting horizontal x, integrating the polar radius and sin^(S-2)
angle, and then the remaining beta integral. All beta arguments
displayed are strictly positive, hence the steps are ordinary
positive convergent integrals. This yields
[
 \|W_u\|_2=1/(3\pi),\qquad
 \|W_x\|_2^2=\frac{21\,2^{1/4}}{400\pi V},\qquad
 V=\sum_{k\ge0}\frac{(3/4)_k}{2^k k!(4k+1)}.
]
The latter simplification uses the gamma recurrence and
(Gamma(1/4)\Gamma(3/4)=\pi\sqrt2), with
(B(1/4,1/4)=2^{11/4}\int_0^1(1-s^4/2)^{-3/4}ds=2^{11/4}V).
For U, the unnormalized squared-profile star has value 1/36.

Standard-library replay ht_mixed_K5_higher_spectral_Finner_L2_tail_replay_20261221.py,
SHA fd2c2a9c0de8279b178b44221ceaa2396dde3157f8bfe9758434120c9458fd27.
It lower-bounds V by its first 48 positive rational terms, uses
outward independently verified rational pi and integer square roots,
and gives:
  n>=1   .196068418639621
  n>=2   .015402829196681
  n>=3   .003514466645878
  n>=4   .001211421086464
  n>=5   .000524807323209
  n>=6   .000263268615556
  n>=8   .000087721373312
Compared with earlier wide-cutoff n>=4 bound .009203919655810,
this tightens that genuine whole-mode tail by a factor over 7.59.
A possible matched use: independently cap only modes1+2 in
the archive, then add the global n>=3 ceiling exactly once.
For that archive's existing correction suppliers, use replacement
kernel min(old, pi*e_xy²/16+pi*e_xy³/32). Indeed exact J1(0)=pi/16,
J2(0)=pi/32, and J2(m)/J2(0)<=J1(m)/J1(0)<=P1(m) by the
stochastic increase of the beta index and the monotone square root.
Discarding the additional e_xu e_yu for mode2 retains old spare
suppliers. This is a candidate numerical replacement, not an
unrun whole-period gain.
