# Certified named-branch high crossing shift and derivative correction

This note supplements [the high-frequency endpoint calculation](NONPARALLEL_RANK4_MIXED_BLOCK_HIGH_FREQUENCY_SHIFT.md) for B=N,C=D and the original pure branches P=pi/2,Q=4pi. It certifies the sign of the exact coefficient, which in the earlier note was only numerical. No finite-frequency sign claim is inferred from numerics.

## Decaying derivative bound

In the positive R e-singleton derivative bound use \(W_s=(s-1/2)^2+1/6\). The prior printed coefficient for the first split derivative was bounded but did not exhibit decay. The exact endpoint estimate
\[
\int_0^1 W_s r e^{-r\sqrt{s(1-s)}}ds\le 10/(3r)
\]
uses \(W_s\le5/12\) and \(\int e^{-ra_s}ds\le8/r^2\). Use this at \(r=Rd_\tau\) in the first split derivative and use the exact previously bounded inverse-distance moment \(M=1/3+5\pi/16\) for its weight. Retain the prior estimate \(r^2\int W_s(a_s+s)e^{-ra_s}ds\le10/3\) for the second split derivative and the ordinary derivative bound unchanged. The result is
\[
|E'(R)|/\pi^2\le\frac{2/3+5/(8\mathrm e)}R+\frac{5M}{12R}(1+1/R)+\frac{16}{27R}.
\]
It is genuinely O(1/R), and entirely includes the original \(1/6\) from the real-split averaging. Therefore uniqueness of each sufficiently high bridge holds at every fixed nonzero \(H_0=F(A)G(A)\), and the displacement from \(R_{n,0}=(n+1/2)\pi\) proved in the previous note is \(-9\mathsf C/(4\pi^2H_0 R_{n,0})+o(1/n)\).

## Exact positive half-square pairing

Normalize A=1. Restrict to u>0 by oddness of the inverse-distance kernel and u sine and evenness of w cosine. In the half-square coordinates set \(\eta=1-y^2,\xi=\eta x\), with \(0\le y\le1,\ -1\le x\le1\), \(z=y\sqrt{2-y^2},D_x=1-\eta^2x^2,D_\eta=1-\eta^2\). Then
\[
t=\frac{xz}{\sqrt{D_x}},\quad u=\frac{1-t}{1+t},\quad
b(x,y)=\frac{\eta^4(x+1)^2(1+t)}{\sqrt{2-y^2}}(D_x^{3/2}-D_\eta^{3/2}).
\]
The exact coefficient for the named waves is \(\mathsf C=-(5\pi^2/24)\mathcal I\) where
\[
\mathcal I=\int b(x,y)\sin(\pi u/2)\cos(4\pi u)\,dx\,dy.
\]
To verify the Jacobian, put \(\alpha=\xi/\sqrt{1-\xi^2},\beta=\eta/\sqrt{1-\eta^2}\), so that \(\sqrt h=2/(\alpha+\beta)\), \(t=\alpha/\beta\), and the inverse-distance difference is \((D_x^{3/2}-D_\eta^{3/2})(\alpha+\beta)/2\). The weight was \((\xi+\eta)^2\), and the Jacobian is \(2y\eta\). Their product is the displayed b. This removes the apparent square-root edge singularity at \(\eta=1\).

Truncate x to \([-7/8,63/64]\), keeping all y. The weight satisfies \(0\le b\le2(x+1)^2\) and also \(b\le3(x+1)^2(1-x^2)\le24(1-x)\), since \(D_x^{3/2}-D_\eta^{3/2}\le3(D_x-D_\eta)/2\). Thus the combined absolute omitted strips cost at most \(2(1/8)^3/3+12(1/64)^2=0.004231770833\ldots\).

The executable check_mixed_block_named_shift_interval.py gives a directed enclosure on an exact 128×128 mesh of the retained rectangle. It uses fixed-point integers at scale \(2^{48}\); directed products and divisions by integer floor and ceiling; integer isqrt with one-unit upper ceiling when needed; no binary floating point in any containment assertion. The t interval is obtained from monotone corners: t increases with x and \(|t|\) increases with y because \(t=xz/\sqrt{1-x^2+x^2 z^2}\). For trigonometry use the exact periods 4 and 1/2 to reduce the interval midpoint u, then multiply the reduced scalar by a pi enclosure, evaluate degree-25 sine / degree-24 cosine Taylor with directed arithmetic and an exact rational remainder, and enlarge by the interval's angle radius via the unit Lipschitz constant. The pi enclosure itself is verified by Machin's identity and exact rational alternating-series remainders. Printed decimals are diagnostics only.

The resulting compact pairing lies strictly between .0088927682 and .1043474882. Including omitted strips gives the strict outward bound
\[
0.0046609973<\mathcal I<0.1085792591.
\]
Therefore \(\mathsf C<0\) at the original named P,Q values, \(H_0=1\), and all sufficiently high roots shift to the right of their half-integer pi centers at definite order 1/R. This result uses the exact signed boundary amplitude and published endpoint coefficient, not an oscillatory midpoint fit or a local physical contact subtraction.


[Directed integer interval replay](check_mixed_block_named_shift_interval.py).

