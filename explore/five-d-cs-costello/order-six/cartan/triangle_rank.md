# Rank ten after five integrations on the marked five-loop domains

In the [five integrated length formula](adjacent5.md#the-length-choices)
all three functions on core **three** remain linearly independent
over the reals. Together with the [two nonplanar cores](branch5.md)
and the [cube](full5.md), the ranks in order are
$$
                         2,\quad 3,\quad 2,\quad 3 .
$$
Thus all ten directions survive these five integrations on the
four domains considered separately. This concerns the fixed
shift and isomorphisms. It gives no lower bound on the number
of independent final periods.

## Separating three exterior edges

Use the original zero-based edge order and integrate $4,3,5,11,1$.
The first three lengths meet vertex 1. Put $x=T_{11}$ on the
opposite side of the triangle and $y=T_1$ on the outgoing edge.
Set the remaining lengths at the test to
$$
 (T_0,T_2,T_6,T_7,T_8,T_9,T_{10})=(2,3,1,1,1,1,2).
$$

Among all 58 placements take the three groups with distinguished
edges 6, 8, 9. They contain nine, nine, four placements respectively.
The integrated edges form one component on vertices $0,1,4,6,7$
and leave $2,3,5$ isolated. Each selected edge
$(2,3),(2,7),(3,4)$ joins different components. **Vary just one
selected length at a time.** The [tree exchange argument](full5.md#independence-from-a-spanning-tree)
then shows that every term after removing its square root is
analytic in the selected length through zero. Indeed adding a
missing selected edge to a tree gives a cycle using at least
one other exterior edge. Removing the latter preserves all
integrated powers in the cotree. This argument allows the
triangle among the integrated edges.

A constant dependence of the three full functions would annul
the odd part in the square root of each selected length. Continue
that relation along the positive ray to the test point. The
following three rows must each be annulled. As in the
[signed calculation](signed5.md), each row includes $\pi$
before $1/(6\pi^3)$, here with distinguished length one.
Each entry $m$ denotes the strict interval $(m,m+1)$ for
$10^{24}$ times the corresponding coefficient.

| Edge | $N^2$ | $N^4$ | $N^6$ |
|---:|---:|---:|---:|
| 6 | -2516747916137173 | -27198800006391 | -11083916627212 |
| 8 | 1399668489869555 | -94067769360840 | -1327837303646 |
| 9 | -9488916549744 | 3679839073037 | 245877568179 |

The determinant has positive sign even with these integer intervals.
This proves independence. The table evaluates the 22 placements
grouped by their distinguished edges. The other 36 placements
enter the full functions as well.

## Exact numerators and compact squares

Use the [same sample recovery](full5.md#exact-recovery-and-bounds)
with the first five primes. The edge permutation in the
[receipt](triangle_rank.json) puts the five integrated lengths
in slots $0,1,2,7,10$. The section length is two. For an upper
bound drop this divisor. The maximum absolute sum of determinant
coefficients is 912. With all five lengths at seven the determinant
is 108094, so a sufficient bound after clearing is
$$
             254270016000\cdot108094^5\cdot7^3\cdot3\cdot912.
$$
Twice this is below the product of primes. The
[replay](triangle_rank.py) checks every unweighted sample
column at two other length settings against the original
position calculation. For each of the nine weighted sums it
then uses the [four rational coefficients](signed5.md#exact-reduction-to-four-coefficients)
and the higher-order recurrence checks. Here the unscaled
pencils from the cotree determinant are
$$
 \begin{aligned}
 A&=83+27(x+y),& C&=x(105+68y),\\
 B_1&=x(30+27y),&B_2&=53x,&B_3&=105+68y+15x .
 \end{aligned}
$$
In particular $C,B_1,B_2$ vanish at $x=0$. Use three squares
to regularize that endpoint and the common corner at infinity.

Take $u=2$, $v=10/9$. In $0<r,q<1$ use $y=v(t^{-2}-1)$,
with the following three choices and absolute Jacobians.

| Square | $x$ | $t$ | Jacobian |
|---:|---|---|---|
| 0 | $u r^2$ | $q$ | $4uv r q^{-3}$ |
| 1 | $u/(rq)^2$ | $r$ | $4uv r^{-5} q^{-3}$ |
| 2 | $u/r^2$ | $rq$ | $4uv r^{-5} q^{-3}$ |

For each polynomial $Z$ write
$\widehat Z=r^{2h}q^{2l}Z$. On square zero use the negative
of the **smallest** $x$ exponent as $h$, and the $y$ degree
as $l$. On squares one and two use total degree as $h$ and
the degree in $x,y$ respectively as $l$.
In all cases $\widehat Z$ is polynomial in $r^2,q^2$.

Write $B,E,F$ for $\widehat B_1,\widehat B_2,\widehat B_3$.
Put $H=E$ on square one and $H=q^2 E$ otherwise.
The compact pair sums in order are
$$
 (\widehat D_1,\widehat D_2,\widehat D_3)=
 \begin{cases}
 (F+r^2 H,F+r^2 B,B+H) & \text{square zero},\\
 (F+H,B+r^2 F,B+r^2 H) & \text{squares one and two}.
 \end{cases}
$$
With $L=\sqrt{\widehat A\widehat C}$ all angles are given by
$$
 \begin{aligned}
 \alpha_2&=\arctan(rH/L),\\
 (\alpha_1,\alpha_3)&=
 \begin{cases}
 (\arctan(rB/L),\pi/2-\arctan(rL/F)) & \text{square zero},\\
 (\pi/2-\arctan(rL/B),\arctan(rF/L)) & \text{squares one and two}.
 \end{cases}
 \end{aligned}
$$

Take common denominator exponents and extract the lowest
powers across the nine columns as on the cube. Explicitly, if
$N/P$ multiplies $1/\sqrt C$ or $\sqrt A\,\alpha_i$, the
$r$ exponent before the Jacobian is $2(h_P-h_N)$ plus $h_C$
or $-h_A$ respectively. The analogous $q$ exponent uses $l$.
Apparent poles occur at both $r=0$ and $q=0$, including
$q^{-12}$ on two squares. They are removable in each sum by
the [Laurent argument](signed5.md#compact-squares-and-cancellation-at-the-origin)
in each coordinate. Indeed, after multiplying by the finite
common powers the numerator is jointly analytic near the origin.
Its Taylor coefficients in each variable below that power
vanish for almost every fixed real value of the other variable
by absolute convergence, and therefore vanish identically.
The numerator is thus divisible by the product of both powers. Four additional settings per square check the
transformed expressions against the original rational and angle
formulas.

## Analytic bound and a single rule per axis

All eight compact pencils have nonnegative coefficients and
positive constant terms. The same rational scan as in the
[analytic bound](signed5.md#uniform-bound-and-certified-integration)
gives relative variations below $3/10$, with radius $1/8$
and circle radius $1/20$. Include the additional domains
$|q|\le1/20$ while $r$ is on its disk. For each compact pencil
$P$ the extra checks are
$$
  \frac{P(a_1+1/8,1/20)-P(a_1,0)}{P(a_0,0)}<3/10
$$
on the same 64 intervals $[a_0,a_1]$ by Taylor positivity.
Both circles may therefore be used in succession by the
maximum principle, bounding negative powers by their circle
values in each variable. The new arguments with the extra
$q^2$ factor are $rq^2 Q$ with $Q=106/L$ of magnitude below
$9/4$. For the $q$ disk the change of $q^2$ from the centre
times $|Q|$ is bounded by
$$
               ((9/8)^2-1)\,9/4 < 3/4.
$$
With $r$ on the small circle the whole argument is bounded by
$(9/8)^2(9/4)/20<3/4$. On the $r$ disk $q$ is real
or $|q|\le1/20$. In the latter case use $(9/8)(9/4)/20^2<3/4$. Thus
the same distance-to-line argument and logarithm bounds apply.
All other arguments are already in the earlier form with
quotient of magnitude below six. The numerator norm estimate
now uses $|\sqrt{\widehat A}|<16$. The receipt gives the
integer ceiling $M$ of the largest resulting bound on each
square.

For a single variable take $R=5/4$ and
$z=(2+w+w^{-1})/4$. At $w=R e^{i\theta}$ the distance from
$(1+\cos\theta)/2$ is at most $(R-R^{-1})/4<1/8$, and
the same holds on $R^{-1}\le|w|\le R$. The Laurent coefficients
of the continued function are bounded by $M R^{-|j|}$.
Opposite coefficients agree by inversion. Pairing powers
$w^j+w^{-j}$ gives a degree-$j$ polynomial in $z$ by the
two-term recurrence. Thus on the real interval the error after
degree $2n-1$ is at most $2M R^{-2n}/(1-1/R)$.
One positive $n$-node Gauss–Legendre rule on the entire axis
is exact on this polynomial. Replacing both axes costs at most
$$
                 8 M R^{-2n}/(1-1/R)
$$
by the two uniform operator bounds. On each square choose the
first $n$ making this less than $10^{-33}$. Use 512-bit real
balls, add the three errors and restore $\pi$.

With the [folded stream](fold.md#replay-and-rank-scope), run

~~~sh
python3 -B triangle_rank.py /tmp/fold.jsonl --cache /tmp | cmp - triangle_rank.json
~~~
