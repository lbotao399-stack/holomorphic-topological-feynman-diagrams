# All first readings on cube 298

[Complete signed coefficients and counts](result.json) ·
[Mixed dipole powers](weighted.md)

In the order $1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$, the
[bare row](../result.json) $K$ and the two entries
$$
 F=\langle Y_{57}(9,11)\rangle,\qquad
 D=\langle Y_{01}(10,11)\rangle
$$
have rank three over the rationals. Here $Y_{uv}(i,j)$ denotes the
current on $u\to v$ for unit injection at $i$ and withdrawal at
$j$. Brackets denote integration against the original signed
density. These are ranks of formal coefficient rows. The result
does not require any arithmetic independence of the periods.
It evaluates the two inputs left in the
[reduction to three columns](../../cube_first.md).

| Coefficient | $F$ | $D$ |
|---|---:|---:|
| $1$ | $473607301470273763/938628543283200000$ | $49976955753990993031/20499647385305088000$ |
| $\zeta(3)$ | $-247722067768349567/56491532697600000$ | $-4432990051082119/209227898880000$ |
| $\zeta(5)$ | $-11073137094549923/2824576634880000$ | $-93628235484293/4943009111040$ |
| $\zeta(3)^2$ | $3883/4402944000$ | $97817/39230231040$ |
| $\zeta(7)$ | $151032234877/17244057600$ | $54209036429/1280987136$ |

## Paired level-eight position integrals

The signed archive for $F$ uses the
[critical divergence](../../cube_first.md#local-transfer-for-the-other-column).
For $D$ keep the original dimension 16 by the
[Gaussian identity](../../../../../notes/reviews/2026-12-13-cube-gaussian.md).
In the dual labels write $d_{ab}=|x_a-x_b|^2$.
Contract $(x_2-x_0)\cdot(x_4-x_5)$ and transfer its derivative at
4. For each $i=0,1,3$ the signed contribution to the bare integrand
is the product of its power $p_{4i}$ with
$$
           (d_{2i}+d_{04}-d_{24}-d_{0i})/d_{4i}.
$$
Terms with numerator $d_{ii}$ vanish. The original integer weights
are those of tag D. The common divisor for $F,D$ is
$112\Gamma(8)=564480$. Thus both can be run through the same
[crossed pivots](../README.md#two-crossed-divergences).

The [joint reduction](both.py) records 165,527 positions before
cancelling zero pairs and 162,916 after. It chooses $H=4$ or $5$
with opposite $B=2$ or $0$ and vacant $HB$, exactly as in the
bare recurrence. The other vertex $9-H$ may now have power
$-1$ to its opposite $2-B$. The divergence uses only the vacancy
at $HB$. Every nonzero output passes the strict pair and triple
tests and raises the arm from $H$ to the completing vertex by one.
There are 328,574 such pivots. After identifying the interchangeable
anchors 1 and 3, the terminal counts are 214,199 for $F$ and
371,109 for $D$. The factor $1/112$ enters at this stage. The
remaining $1/\Gamma(8)$ is part of the common radial normalization.

## Signed arms and bridges

Apply the [two-star argument](../README.md#two-star-dimensions)
separately with the same shifted dimensions. A three-arm terminal
uses the [negative-star rule](../../cube_lift.md#negative-powers-at-a-conformal-star)
and ordinary triangle integration. If a remaining four-arm list
has a nonpositive entry the same triangle rule applies again.
For two four-arm terminals eliminate the signed links of the
second star by raising its dimension. The [expansion](signed.py)
gives 2,360,792 terms for $F$ and 4,669,072 for $D$.

Call the power between the two moving points $h$. It ranges
from $-1$ to 7. At $h\le0$ the point with the ordinary star has
exactly two positive direct arms to the three fixed points. Its
third positive link is the one to the star centre. The triangle
rule applies there with the remaining nonpositive links, then
at that star centre. This leaves only one elevated star with
direct powers. Combined with the three-arm terminals these products
give 9,318 and 10,050 plane rows respectively.

For $h>0$ denote the orders of the two moving points at a fixed
point $j$ by $l_j,r_j$. A direct power $b$, arm $a$ at $j$,
arm $w$ to the moving point and star dimension $2q$ give order
$b+\max(0,a+w-q)$, allowing logarithms. Throughout, including
the signed cases, both orders are at most seven and
$h+l_j+r_j\le15$. Set $k_j=\min(7,15-h-r_j)$.
The [endpoint solver](elevated.py) matches Laurent coefficients on
the left at these bounds, keeping the elevated star on the right.
Modular elimination only selects independent columns. The rational
solution is multiplied back against **every** coefficient, including
those outside the pivot rows. At $(7,7,7)$ a sequence of shorter
matrices retains the first independent columns of each prefix.
Solving groups of at most 500 right-hand sides separately then
summing is exact by linearity.

### Bounds for the additional derivative columns

At $h=6,7$ one can include $\Delta_x U(x)/4$ among the left
functions. The source $U$ is a star times direct powers at the
next bridge exponent $h+1$. Its moving star arm is at most six,
so differentiating twice is locally integrable at separated
anchors. Its orders at 0 and 1 are at most $k_j-1$ and at
infinity at most $k_\infty$. At each finite anchor a derivative
costs at most one inverse radius by splitting into the near
and far parts of the radial estimate for the star. In particular
$U$ has order at most six. At infinity inversion gives decay at
least $|x|^{-2(15-h-k_\infty)}$, up to logarithms, and each
derivative improves the exponent by one. These bounds imply
vanishing of the boundary terms of Green's identity at fixed
$y$ away from the anchors. Indeed the finite surface powers
are at least $15-12-1=2$, and the powers of the large radius
are at most $15-2h-2(15-h-k_\infty)-1\le-2$.

Writing $d\mu(x)=d^{16}x/\pi^8$, the two cases give
$$
 \int |x-y|^{-2h}\frac{\Delta_x U(x)}4\,d\mu(x)=
 \begin{cases}
 -6\int |x-y|^{-14}U(x)\,d\mu(x),&h=6,\\
 -U(y)/6!,&h=7 .
 \end{cases}
$$
The first follows by $h(h+1-8)=-6$ with no contact term
at $y$, and the second by the flux of $|x-y|^{-14}$.
For the raised bridge the right direct order at infinity
decreases by one because its total weight drops by one.
Consequently the bounds
$(k_0-1,k_1-1,k_\infty)$ on the new left endpoint
are admissible, and the power-seven calculation applies recursively.
For the contact the two orders sum to at most seven at finite
anchors and eight at infinity. The latter suffices because their
combined weight is $8+9=17$, giving decay at least
$|y|^{-18}$ up to logarithms. Equivalently one can reduce the
right arm at infinity by one and use the ordinary weight-16
bound. Thus both sides are absolutely integrable after adjoining
the right endpoint.

## Angular evaluation and recovery

For each current combine the product term and seven positive
bridges. The [angular identities](../README.md#angular-integration)
apply to this sum. The numerator check, every pole cancellation
and the three zero coefficients of the auxiliary moments are
made on the sum before using any special values for those moments.
The $F$ sum has 62,962 rows and 28,409 partial fractions. The $D$
sum has 69,539 rows and 30,446 partial fractions. Both pass all
27 polynomial checks.

The [reconstruction](assemble.py) uses the 153 incidence and
signed symmetry equations of rank 45. With slots numbered
edge first, then injection at 8, 9 or 10 against 11, the free
entries 34, 38, 47 are
$$
      F,\qquad (D-K+h)/2,\qquad h,
      \qquad h=\langle Y_{10,11}(10,11)\rangle=3K/8 .
$$
Here $h$ now denotes the direct reading. Every one of the 48
entries is in the receipt, together with its certified sign
and a nonzero minor for $K,F,D$. There are 19 positive, 29 negative
and 0 zero entries.

At a nonzero balanced direction $(a,b,c,-a-b-c)$ the coefficients
of $F,D$ on edge $e$ have the form
$$
             u_e(a-b),\qquad v_e(a+b+2c),
$$
with both rational vectors listed in the receipt. Incidence at
a site with nonzero injection supplies $K$. Hence the full rank is
$$
     1+\mathbf1_{a\ne b}+\mathbf1_{a+b+2c\ne0}.
$$
With $K$ supplied, exactly 60 pairs suffice for every direction,
by the test $u_e v_f\ne u_f v_e$. To obtain the constants by cuts
also require the complement of the selected labels to put the
four sites in distinct components. Summing the currents across
one such component gives its injection pointwise. The minimum
becomes six with exactly 36 sets. In a nonempty ordered list of
nonzero directions, using a constant at every position except
one therefore gives at least the displayed rank with each indicator
tested for occurrence **anywhere** in the list.

Under the normalized dipole weights of the [mixed calculation](weighted.md)
the symmetry equations still hold since they preserve the direct
reading. Substitute
$$
 h\longmapsto \frac{3+i}{8+i+j}K,\qquad
 D\longmapsto\frac{8(5+j)}{5(8+i+j)}D .
$$
For the second formula the exterior transfer at fixed exterior
resistances is linear in the middle-segment omission probability
$1-\rho$, by the one-chain voltage law. Its normalized mean
changes from $5/8$ to $(5+j)/(8+i+j)$. This evaluates 32 entries
at every weight. The remaining 16 use the single unevaluated
correction in the mixed calculation. On $(i,j)=(3r,5r)$ the
correction vanishes and **all** the original first entries recur.

## Replay

Use fresh working directories. The positive bridges resume by
completed groups of left endpoint functions in the same directory.

~~~sh
src=$PWD
cd "$(mktemp -d)"
python3 -B "$src/../../cube_first.py" --archive slot.gz | cmp - "$src/../../cube_first.json"
python3 -B "$src/both.py" >both.json
for z in F D
do
  (
    cd "$z"
    python3 -B "$src/signed.py"
    for h in 1 2 3 4 5 6 7
    do
        python3 -B "$src/elevated.py" "$h"
    done
    python3 -B "$src/../evaluate.py" total
  )
done
python3 -B "$src/assemble.py" | cmp - "$src/result.json"
~~~
