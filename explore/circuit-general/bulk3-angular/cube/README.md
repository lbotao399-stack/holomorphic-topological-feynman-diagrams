# Exact signed bare period of cube 298

At the [original unit frame](../README.md#current-and-orientation-conventions)
the answer is
$$
\begin{aligned}
 K_{298}={}&\frac{152431879628369}{319987003392000}
 -\frac{33733056095591}{8147817216000}\zeta(3)
 +\frac{106}{49116375}\zeta(3)^2\\
 &-\frac{20721857}{5598720}\zeta(5)
 +\frac{35365361}{4276800}\zeta(7),\\
 -38896254174646374&<10^{28}K_{298}<-38896254174646373 .
\end{aligned}
$$

The [exact coefficients](result.json) also evaluate each of the seven
bridge powers separately. The calculation starts from the original
graph. It uses the [dual octahedron](../cube_lift.md) and the
negative-star identity there. A paired divergence makes at least one
endpoint ordinary in dimension 16, permitting evaluation of the
remaining endpoint in dimensions through 28. Only the bare input of
the [three-column current formula](../cube_first.md) is evaluated here.

## Two crossed divergences

Write $p_{ij}$ for the exponent of $|x_i-x_j|^{-2}$ in the
dual position integral $I(p)$ with measure $d^{16}x/\pi^8$ at
each moving point. Complete the six labels by $A=6$ to give sum
16 at each vertex. For a tuple from the chain polynomial use its
coefficient times $\prod_{e=1}^{12}\Gamma(p_e)$ on the twelve
original dual links. The overall divisor is $\Gamma(8)$.
Every pair has power below eight. Every triple has sum below 16.
By complementary sets these are all the
[strict cuts](../wagner/README.md#strict-cuts-including-negative-powers)
for seven labels, including powers of either sign.

Choose $H=4$ or $5$, with opposite vertex $B=2$ or $0$ respectively,
and let $F=9-H$, $C=2-B$. The powers $p_{HB}=p_{FC}=0$,
$p_{HA}\le0$ and $p_{FA}\le0$ occur throughout the reduction.
The latter three conditions are needed at the terminals and are
checked there. While $p_{HA}<0$ and $H$ has four positive arms,
choose $i$ from $F,1,3,C$ and put $h=p_{iH}$, $u=p_{iA}$, $v=p_{iB}$.
Write shifts of $p$ by listing the links raised or lowered by one.
Set $p'=p+(+iB,+HA,-iA,-HB)$.

With $A$ at infinity integrate the divergence in $x_i$ along
$x_i-x_H$. One may pin any other two distinct labels. The constant
contribution is $16-2h-\sum_{j\ne i,H,A}p_{ij}=u-h$. The remaining
terms follow by polarizing
$2(x_i-x_H)\cdot(x_i-x_j)=|x_i-x_H|^2+|x_i-x_j|^2-|x_H-x_j|^2$.
Moving the $j=B$ contribution with $-HB$ to the left gives
$$
\begin{aligned}
 (u-h)I(p)+v I(p')&=R(p;A,B),\\
 R(p;A,B)&=
 \sum_{j\ne i,H,A}p_{ij}\,I(p+(+ij,+HA,-iH,-Aj))\\
 &\quad-\sum_{j\ne i,H,A,B}p_{ij}\,I(p+(+ij,+HA,-iA,-Hj)).
\end{aligned}
$$
Applying the same identity to $p'$ with $A,B$ interchanged gives
$$
 (u-1)I(p)+(v+1-h)I(p')=R(p';B,A).
$$
Thus
$$
 I(p)=\frac{(v+1-h)R(p;A,B)-vR(p';B,A)}
                  {(1-h)(u+v-h)} .                             \tag{1}
$$
An equation with zero cofactor can be discarded. If $v=0$ the
first equation already closes. Every used input and every nonzero
output passes the strict cuts. At each finite puncture the flux
is bounded by a constant times $r^{15-2p_{ij}}$ for radius $r$
small. At infinity it is bounded by a constant times
$R^{2p_{iA}-16}$ in the first chart, with the corresponding bound
in the crossed chart. Both tend to zero. Absolute convergence of
the displayed integrals allows integration over the remaining points.

Every output in (1) restores $p_{HB}=0$ and raises $p_{HA}$ by
one. The [recursion](pivot.py) tests nonzero determinants, strict
cuts and availability of all descendants before choosing a pivot.
It uses 26,403 nonzero elimination steps on 53,134 initial tuples.
For $H,A$ respectively, the numbers of positive arms and the
nonzero terminal counts after collection are

| Arms at $H$ | Arms at $A$ | Tuples |
|---:|---:|---:|
| 3 | 3 | 38 |
| 3 | 4 | 4,727 |
| 4 | 3 | 1,844 |
| 4 | 4 | 66,043 |

## Two star dimensions

If either vertex has three positive arms, use the
[negative-star formula](../cube_lift.md#negative-powers-at-a-conformal-star)
and the three-point star integral there. These are ordinary products
of at most two four-point stars with direct powers. In the last row
of the table we have $p_{HA}=0$. Keep the ordinary star at $H$
with arms to $F,C,1,3$. At $A$ write $s=-p_{AF}$ and denote the
powers to $B,C,1,3$ by $a_j$. For each composition
$\sum_j m_j=s$ take the star of dimension $16+2s$ with powers
$a_j+m_j$, subtract $m_j$ from $p_{Fj}$ and multiply by
$$
 s!\prod_j\frac{\Gamma(a_j+m_j)}{m_j!\Gamma(a_j)}.
$$
The three fixed points $C,1,3$ may be placed at $0,e,\infty$
with $|e|=1$. The moving points are $F,B$ and the new power between
them is $g=p_{FB}-m_B$. This [expansion](stars.py) has 909,353
terms, all with $0\le g\le7$. The 484 terms with $g=0$ have a
vacant arm allowing two successive three-point evaluations.
Including these terms there are 33,285 nonzero collected product
terms and 7,756 product plane rows.

Let $d_j$ be a direct power at a fixed point $j$, $a_j$ the star
arm there, $w$ the arm to the moving point, and $2q$ the star
dimension. The endpoint order at $j$ is
$d_j+\max(0,a_j+w-q)$ by local radial integration, allowing a
logarithm at equality. Call the left and right orders $l_j,r_j$.
The driver checks $l_j,r_j\le7$ and $g+l_j+r_j\le15$.
The same bounds after inversion handle infinity.

For $g>0$ keep the elevated star on the right. On the left require
order at most $\min(7,15-g-r_j)$ at each point. If one direct
power is zero and another positive, the simultaneous permutation
of the three points gives a [three-link ladder](../../zigzag-angular/spectrum.md)
on integrating the left point. Otherwise solve for a combination
of these cases and pure powers by comparing all Laurent coefficients
after multiplication by $(z-\bar z)^{12}$ as in the
[ordinary endpoint solver](../path-end/README.md). The
[bridge driver](bridge.py) multiplies the rational solution back
into the full matrix. The auxiliary dilation columns available at
$g=1$ have zero coefficients here.

At $g=7$ allow the [additional columns](../wagner/endpoint_ext.py)
$\Delta_x U(x)/4$ at the left point $x$. Here $U$ is a star times
direct powers with the bridge exponent set to eight. Its moving
star arm is at most six, so the two derivatives under the star
integral are locally integrable at separated anchors. Each used
column has endpoint orders strictly below the left limits. Green's
identity in 16 dimensions then gives
$$
 \int\frac{d^{16}x}{\pi^8}|x-y|^{-14}\frac{\Delta_x U(x)}4
       =-\frac{U(y)}{6!}.
$$
Indeed the sphere area $2\pi^8/7!$ times $-14/(4\pi^8)$ gives
this coefficient. At each finite hub the source order is at most
six and differentiation costs at most one inverse radius per
derivative, with logarithms allowed. The surface terms vanish.
At infinity the undifferentiated source decays at least as fast
as $|x|^{-4}(1+\log |x|)$ by inversion. The contact multiplied by
the right endpoint is integrable since the sum of their orders is
at most seven at every hub. Strict bounds are checked before use.

| $g$ | Input terms | Groups of bounds | Left functions | Functions solved | Full coefficient comparisons | Plane rows |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 5,289 | 1 | 25 | 4 | 3,120 | 17,431 |
| 2 | 26,995 | 1 | 124 | 39 | 33,228 | 18,827 |
| 3 | 80,077 | 2 | 445 | 158 | 146,466 | 21,219 |
| 4 | 162,768 | 4 | 1,188 | 539 | 529,886 | 22,431 |
| 5 | 235,224 | 6 | 2,478 | 1,281 | 1,322,616 | 23,647 |
| 6 | 242,048 | 12 | 5,806 | 3,323 | 3,447,002 | 25,152 |
| 7 | 156,468 | 21 | 7,731 | 4,593 | 4,693,113 | 25,034 |

## Angular integration

With $b=\bar z$, the angular measure supplies
$-\Gamma(8)(z-b)^{14}d^2z/(14!\pi)$, cancelling the original gamma
divisor. Write $X=\log(zb)$, $Y=\log((1-z)(1-b))$ and use the
[ladder letters](../../zigzag-angular/diagonal.md) $F,G,K$ here.
A plane row $(i,j,k,l,r,n,p,q,f,c)$ denotes
$$
 c\, z^i(z-1)^j b^k(b-1)^l (z-b)^{-r} F^n X^pY^q f ,
$$
where an empty final factor means one, with measure $d^2z/\pi$.
Products are taken in the two squared distances before converting
back to these rows. The [integrator](evaluate.py) expands each
rational coefficient around $0,1,b,\infty$ in $z$ and verifies
the recombined polynomial identity after clearing all denominators.
It applies the [boundary rule](../../zigzag-angular/integration.md)
to the complete sum at each stage. The larger dimension of the right
triangle permits odd simple poles beyond those removed by the
ordinary diagonal argument. The [moment proof](diagonal.md) handles
exactly these residuals. It also evaluates every bridge separately.

For the combined check first collect all 55,206 nonzero plane rows
and integrate again. The sum of the eight evaluations agrees even
before replacing any of the three additional moments in the proof.
In particular both the $\zeta(4)$ and $\zeta(6)$ contributions
cancel. To verify the sign use
$$
 (1-2^{1-s})\zeta(s)=
 \sum_{k\ge0}2^{-k-1}\sum_{j=0}^k
      \frac{(-1)^j\binom{k}{j}}{(j+1)^s}.
$$
The inner sum is the integral of $(1-t)^k$ against
$(-\log t)^{s-1}dt/\Gamma(s)$ on $[0,1]$, a probability measure.
Summing the geometric series proves the identity and gives a tail
bound $2^{-120}$ after 120 rows. Rational interval evaluation yields
the strict enclosure at the beginning.

A [separate real Euler calculation](../../../../notes/reviews/2026-12-13-cube298-euler.md)
checks the divergence coefficients, pole cancellations and all eight finite values.

## Replay

Use a fresh scratch directory. Completed bridge groups are checkpointed
by their three order limits and may be resumed after interruption
with the same inputs. Each of the eight pieces and the total is
evaluated from its own plane rows. Run from this directory.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
src=$PWD
work=$(mktemp -d)
cd "$work"
python3 -B "$src/diagonal.py" | cmp - "$src/diagonal.json"
python3 -B "$src/pivot.py" >pivot.json
python3 -B "$src/stars.py"
for h in 1 2 3 4 5 6 7
do
    python3 -B "$src/bridge.py" "$h" --resume
done
for part in products path1 path2 path3 path4 path5 path6 path7 total
do
    python3 -B "$src/evaluate.py" "$part"
done
python3 -B "$src/evaluate.py" | cmp - "$src/result.json"
~~~
