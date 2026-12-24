# Exact retained-larger-height boundary finite part in mode-zero spare matching

Corrected canonical fixed 2244343341; actual moving real mode
zero with ordinary xy/xu and half yu. Let \(v=\max(R_x,R_y)\).
For fixed \(v_0>0\), restrict both the original spare strip
and the exact leading matched density to \(v\ge v_0\).
Then their difference at \(h^3\log(1/h)\) has coefficient
\[
 V(v_0)=-\frac{16\sqrt\pi}{45}M(v_0),\qquad
 M(v_0)=\int_{R\ge v_0}P_3\,d\nu,\qquad
 d\nu=(2/\pi)(P_0P_3)^{3/2}P_5dA .
\]
This is strictly negative. Its finite part is explicitly
\[
 M(v_0)=\frac{\log(1/v_0)}{6\pi}
       +\frac{4\log2-1}{12\pi}+o(1),\qquad
 \lim_{v_0\to0}\left(V(v_0)+\frac8{135\sqrt\pi}
                                   \log(1/v_0)\right)
       =-\frac{4(4\log2-1)}{135\sqrt\pi}.
\]
This is a face in the next matching problem, not by itself
the full physical \(h^3\log\) coefficient.

In the main anchor3 chart use \(s=r^\beta,\ 0<\beta<1\),
\(r=R_u\), \(s=\min(R_x,R_y)\), and take the remaining
larger retained site in its exact measure, with v≥v0.
True retained attenuation divided by s tends to \(P_3\)
of that larger site whenever the small site aims at anchor3,
by the exact distance formula; it is uniformly ≤1/v0.
The smaller site at anchor0 gives zero symmetric normalized
correction by fixed-angle separation, and the other smaller
angular directions vanish by the original ν height estimates.
The larger-site geometric ratio differs from one on its
smaller \(r/v\) scale, so it has no limiting coefficient in
\((r/s)^2\), including the cross term. The exact J0 first
derivative matters only for the y-small order, as before.
The earlier normalized even bound, Lorentz angular law
and retained rescaled-angle bounds justify dominated convergence
through \(s\) by \(ds/s=\log(1/r)d\beta\); the limiting
small-angle factor is exactly −8/15 in *each* order.
The remaining angular variable of the larger site lies on
the fixed compact v≥v0, with its true unsimplified profile.
For the original near3 angular wings and low s,
the uniformly bounded original normalized conditional
angular masses and larger v≥v0 show \(O_{v0}(r^2)\)
using retained attenuation s/v. Leading wings same.
The actual full foreign angular charge is \(O(r^2)\);
actual near0 is \(o(r^2\log(1/r))\) by the scale-free
conditional proof for the higher-mode increment, whose
near0 part applied to the entire original shell.
Thus no exterior changes this fixed-face coefficient.
The physical shell prefactor is
\(8\pi\sqrt\pi/(8\pi)=\sqrt\pi\) before summing
two smaller-site orders and retaining \(M(v_0)\);
integrating \(r^2\log(1/r)\) gives the factor \(1/3\).

For the explicit finite part, use the exact Fermi
coordinates of the B coefficient: \(x=\tanh v_F\),
\(q=\log|z|\) in the half plane with ideal 0/3/5 at
infinity,0,−1 and polar center \(z=i\).
Then
\[
 R=\frac{\sqrt{1-x^2}}{\cosh q},\quad
 P_3=\tfrac12\sqrt{1-x^2}\,e^{\pm q},\quad
 d\nu=\frac{\sqrt{1-x^2}}{8\pi(\cosh q+x)}\,dx\,dq .
\]
Either sign in P3 gives the same symmetric q integral.
The height guard is \(|q|\le Q=\operatorname{acosh}
(\sqrt{1-x^2}/v_0)\) when \(|x|\le\sqrt{1-v_0^2}\).
Pair q and -q to get
\[
 M(v_0)=\frac1{8\pi}\int_{|x|\le\sqrt{1-v_0^2}}
       (1-x^2)\left(Q-x\int_0^Q\frac{dq}{\cosh q+x}\right)dx.
\]
On the guard, \(Q-\log(1/v_0)\) tends to
\(\log(2\sqrt{1-x^2})\) and differs from it by at most
\(\log2\). Missing endpoint measure times \(\log(1/v_0)\)
tends to zero. The second integral increases to
\(\arccos x/\sqrt{1-x^2}\), whose product with
\((1-x^2)x\) is absolutely integrable. Thus these
limits are dominated. Elementary log integration gives
\(\int_{-1}^1(1-x^2)\log(2\sqrt{1-x^2})dx
=(8/3)\log2-10/9\)
(use x→−x for log(1−x²) then integrate \((2y-y²)\log y\)
on [0,2]). Integration by parts gives
\(\int_{-1}^1 x\sqrt{1-x^2}\arccos x\,dx=-4/9\).
Combining them proves the finite part shown above,
with no period recognition or numerical inference.
