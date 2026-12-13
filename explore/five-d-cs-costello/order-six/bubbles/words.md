# Currents on all four edges of the parallel pair

The [two-path identity](README.md) extends to arbitrary finite words
with insertions on the four changing edges. The transformation below
never raises the length. We use positive moments of the original
currents. Derivatives of the negative-exponent generating function
carry the sign of their own word length.

Use the [same coordinates and signs](README.md#local-network-coordinates).
Let $Y$ be the total current entering the pair, let $m,n$ be the two
tail parameters of the split shape, and put $W=Y+mp+nq$. For two
vectors let $[p,q]=p^1q^2-p^2q^1$. When this bracket is zero, both
original forms vanish identically by the two holomorphic factors.
Assume henceforth it is nonzero.

Let $P$ be any polynomial in the four ordered internal currents,
with coefficients that may themselves contain outside currents.
On the split pair substitute, in order,
$$
 Z,\quad Z+p,\quad Y-Z,\quad Y-Z+q,
 \qquad Z=uW-\frac{[W-Y,q]}{[p,q]}p .
$$
Indeed the quotient in this formula is $m$.
Expand the resulting polynomial into monomials
$u^j W^\alpha Y^\beta$, where the two exponents on each vector
specify its coordinate powers. Write $|\alpha|$ for the total degree
of those powers and $(a)_d=\prod_{r=0}^{d-1}(a+r)$, including
$(a)_0=1$. On the target shape write $D$ for the current on its
direct edge and $Y$ for the sum of $D$ and the first current on its
three-edge path. Form the target polynomial $T_{p,q}P$ by making
the replacement
$$
 u^j W^\alpha Y^\beta \longmapsto
 \frac{(3/2)_j}{(3)_j}
 \frac{(3)_{|\alpha|}}{(5/2)_{|\alpha|}}
 D^\alpha Y^\beta
$$
linearly on the expansion. Every term uses at most as many current
factors as the original polynomial. For example the first edge with
one free holomorphic coordinate $a$ maps to
$$
 T_{p,q} Z^a=\frac35D^a-
       \frac{[(6/5)D-Y,q]}{[p,q]}p^a.
$$

Write the insertion after the source arguments of the signed kernel.
Then
$$
 K_{22}(p,q;P)=-\frac13\left(
 K_{13}(p,q;T_{p,q}P)-K_{13}(q,p;T_{p,q}P)\right).
$$
Both terms use **the same polynomial with the original ordered charges**.

## Proof

At fixed tails and parallel resistance, $W,Y$ and all exterior currents
are independent of the share $u$. The split density in the share is
proportional to $u^{1/2}(1-u)^{1/2}$ and the direct-path density to
$u^{3/2}(1-u)^{-1/2}$. The two normalized moments of order $j$ are
$(3/2)_j/(3)_j$ and $(5/2)_j/(3)_j$, respectively, by the beta integral.
In the direct-path shape $D=uW$. The stated map thus equates the
normalized integrals term by term. The signed mass ratio is $-1/3$
on the first triangle. On the second triangle the new tail order and
charge order both reverse. This preserves $W-Y$ and the formula for
the original $m$, while the bracket changes sign. This gives the
other term. Current boundedness implies absolute integrability under
the same hypotheses as the bare forms. A second disjoint pair can be
treated by applying the identity again.

## Independent checks in rational arithmetic

[words.py](words.py) implements the map. For each of the 26 original
core and multiplicity tests, it solves the two grounded networks in
both tail orders at five rational share nodes. Every exterior current
agrees. The test integrates the resulting polynomials of degree at most
four using Lagrange interpolation and the arcsine moments
$\binom{2j}{j}/4^j$. It includes the share weights $u(1-u)$ and $u^2$
before normalization. The [receipt](words.json) covers 520 network
solves and 25,740 identities for the 495 monomials of degree zero
through four on eight internal edge coordinates. The
[original density tests](test_local.json) separately check the signs
and the relative unnormalized factors.

~~~sh
python -B words.py | diff - words.json
~~~

The [ladder comparison](integrated.py) additionally performs the
integrations on both sides for graph 1 and its target graph 0. It uses
the separate original ladder formulas, with both charge orders kept
through integration. The [integrated receipt](integrated.json) covers
all 165 internal monomials of degree at most three and three words
also carrying an exterior current. All 168 identities have nonzero
left sides. Run `python -B integrated.py` to repeat the comparison.
