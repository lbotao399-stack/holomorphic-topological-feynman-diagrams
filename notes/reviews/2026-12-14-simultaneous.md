# A bounded test for the two-sided series split

I checked the [simultaneous network argument](../../explore/circuit-general/six-loop-three-dimensions/general/networks/simultaneous.md).
Its sufficient coefficient test (8) has a simplification independent of the
mark count. In the complete five-vertex case, a two-sided test passes precisely
on a split of lengths two and one, with **one** reading on the longer side
and any positive number on the shorter one. The component compatibility
conditions in that note still apply.

## All effective lengths

Use $a,b$ for the effective lengths of the two sides and $u,v$ for their
reading counts as in (8). The polynomial there has degree $L=u+v$.
Ignore multiplication by nonzero constants when testing one coefficient.
For $j=L-k$ its coefficient equals
$$
\frac{(-1)^u(a-1)!(b-1)!u!v!}{(a+b+j-1)!\,k!}
\sum_{l=\max(0,k-v)}^{\min(u,k)}(-1)^l
\binom{k}{l}
\binom{a+v-k+l-1}{a-1}
\binom{b+u-l-1}{b-1}.
$$
Indeed keep $u-l$ powers of $x$ from the left factor and $v-k+l$
from the right. Apply the integer beta integral and collect factorials.

If $u\ge a$ and $v\ge b$, take $k=a+b-1\le L$.
Extend the sum to $0\le l\le k$. Both top arguments stay nonnegative,
and each added summand has a zero binomial. This is an alternating
difference of order $k$ of a polynomial of degree at most $a+b-2$.
Hence this coefficient vanishes.

Otherwise interchange the sides if necessary so that $u<a$.
The interchange replaces $x$ by $-x$ and leaves the test unchanged.
Then $k\le L\le a+v-1$, and the displayed sum is
$$
 [X^{a-1}Y^u](1+X)^{a+v-k-1}(1-Y)^{-b}(1-Y-XY)^k .
$$
This follows by expanding the last factor as $(1-(1+X)Y)^k$.
For $k\ge u+b$ expand instead in powers $(-XY)^m$.
The coefficient becomes
$$
 (-1)^u\sum_{m=0}^{u}\binom{k}{m}
 \binom{k-m-b}{u-m}\binom{a+v-k-1}{a-1-m}.
$$
The terms have one sign and $m=u$ is nonzero. The coefficient for $k=0$
is always nonzero. Thus the test needs at most $u+b-1\le a+b-2$
nontrivial coefficients, regardless of $L$.

For $b=1$ the test passes exactly when $u<a$ or $v=0$.
Indeed when $u<a$, for $1\le k\le u$ the original sum extends to
$l=0,\ldots,k$ and becomes
$(-1)^k\binom{a+v-k-1}{a-1-k}$ by taking the finite difference.
For $v=0$ the original integral has coefficients of alternating,
strict signs. Together with the two-sided failure criterion this proves
the stated classification, including $a+b\le3$ by symmetry.
The general finite test is needed. For example $a=3,b=2,u=1,v=2$
gives a zero quadratic coefficient.

## Independent checks

For the conductance change in (1) of the network argument,
the Jacobian of the source transformation is the $H$th power of
the affine tree ratio $1+(c-1)\rho$. Dividing by the changed $U^H$
therefore contributes $c^H$. Changing the radial integration variable
contributes $c^{-d_e}$ and the averaged column and repeated readings
give $c^{1+k_e}$. Differentiating the resulting identity on test functions
moves the source derivative by integration by parts, with the positive
multiplier $H-d_e+1+k_e$.

In (4), contraction of a basis vector after exterior multiplication yields
the identity minus the reverse order at that coordinate. Differentiating
the covector itself gives $H-p$ on exterior degree $p$ and differentiating
the homogeneous tensor gives $r_e$. The contraction term acting first
vanishes because a repeated column enters that determinant.
The simultaneous changes of basis in (5) preserve the determinant since
they act on the local parallel rows. Every parent junction supplies one
exterior column, and each remaining parallel column or marked slot can add
at most one current of its own edge. These counts suffice in both span
inclusions.

The [integer replay](2026-12-14-simultaneous.py) checks the anticommutator
on every exterior basis monomial with $2\le H\le7,\ 0\le p<H$ and
$0\le r_e\le4$. It also compares the bounded test with direct expansion
of all 151,875 coefficients for $a+b\le10$ and $0\le u,v\le14$.
The [receipt](2026-12-14-simultaneous.json) has 4,237 passing tests.
Run from this directory.

~~~sh
python3 -B 2026-12-14-simultaneous.py | cmp - 2026-12-14-simultaneous.json
~~~
