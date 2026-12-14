# Audit of the forward recursion

I checked [the analytic estimate](../../explore/twistor-type-i/twistor/heat/all_uv.md)
and [the induction](../../explore/twistor-type-i/twistor/heat/all_orders.md)
with the stated regular compactification and the affine reference choice.
The base through degree one and the [five-vector theorem](../../explore/twistor-type-i/twistor/heat/higher_sphere.md)
are inputs. The conclusion is coefficientwise in the perturbation series.

## Power counting and partial collisions

Write $m,e,\ell$ for sites, lines and loops, $\delta$ for the number
of marks (zero or one), and $d$ for the extra holomorphic derivative
count in the kernel. A surviving term of metric order $2j$ retains
at least $2e+\delta-j$ exterior differences. The subtle ordinary
case is one exterior action followed by a derivative. For the
midpoint $p$ and barred separation $s$, differentiating the
transport matrix gives
$$
 -2\sum_i\iota_i\partial_{z_i}C
   =\iota_s\sum_j\varepsilon_j\iota_j+
       \sum_j\iota_j\varepsilon_j\iota_s=4\iota_s .
$$
This preserves the extra annihilator condition when every edge
is ordinary. The accompanying calculation checks the sign on
each basis blade. With a mark one uses the entire difference space.
Both give $j\ge K=\max(0,2\ell+2-m)$, with self-loops at a single
site treated by rotation or diagonal degree.

On a shell of radius $r$, multiplying the relative volume, kernels,
angular Taylor gain and metric gain gives
$$
 r^{6(m-1)-5e-\delta-d}\,r^{e-\delta+d}\,r^{2K}
 =r^{2(m-2\ell-1-\delta+K)} .
$$
The exponent is at least $2-2\delta$. The Taylor remainders are
uniform because one rotates and varies the common curvature
parameter **on the entire graph**. After these operations, one
edge is smooth in the rescaled variables with seminorm bounded
by any chosen power of its time ratio. Integrating that ordinary
edge, or deleting the mark itself, supplies the factor
$(L/r^2)^M$ in the marked case. The other factors require only
the smaller graph estimate against joint smooth tests. Disconnected
pieces use the sum of their test orders. This proves the needed
integrability after spatial pairing, even for overlapping
collisions. The same arbitrary $M$ absorbs any finite number of
scale derivatives in the outer annuli. At the surviving marked
order all differences are used, leaving only the combined
exterior product of tests at the root.

## Topology and weights

Return to $d$ for external active valence, $b$ for external
vectors and $r$ for topology degree. Give each open vertex cost
$r_v+1$ and each pure vertex cost $r_v+2$. After shrinking the open
components, $r+2$ is total cost plus the number of open components,
open loops and twice the remaining loop number. A distinguished
degree-$r$ insertion uses the entire budget after counting its
own open component if present. Only leading trees can accompany
it. Each added cubic contributes one external slot. More generally
there are at most $r+2$ subcubic vertices, so
$m=d-2+2\ell+\sum_v(3-d_v)\le d-2+4(r+2)$ for the initial
graphs, also bounding vacuum contributions.

For a mark, $k=2\ell+2-m$ gives
$k+\sum_v(3-d_v)=4-d$. Thus the required moving degree is $d-1$.
The common weight changes by one power of the exponential per
open edge and two per closed edge. For $e_c$ closed edges,
the derivative count is
$$
 3(r-e-e_c)+(d+2e)+(b+2e_c)+e-1+e_c=3r+d+b-1 .
$$
At fixed physical scalar order $s$ the available zeros at either
divisor exceed the normal capacity by
$2r+d+b+2s-(r+1+b)=r+d-1+2s$. This capacity follows from the
$b$ free vector pairings and $r+1$ alternating triples.

The first unsolved valence has length-independent defect, closed
by the equation at infinite length. At valences one through three,
on homogeneous degree $n$ in $p-p_0$ and fixed exterior degree
$f=4-d$, the contraction in the radial primitive anticommutes with
the coefficient differential to $n+f$. The integral divides by
precisely this quantity. Moving the differential off the inputs
then cancels the defect. At four slots only trivalent sites and
$k=0$ survive. The previous geometric primitive and all its pure
holomorphic derivatives vanish at $p=p_0$. The positive-length
consistency equation in five slots therefore supplies precisely
the weighted cocycle required by the five-vector theorem, with
$3(r+1)+b$ derivatives. Its holomorphic cubic preserves the lower
equations. Larger valences have zero local source by the degree
count, so length independence suffices.

## An independent marked square

Remove colour, line and Serre constants as in the rational period
rule. Take three consecutive complex increments $u_1,u_2,u_3$,
root the cycle at zero, and close with marked increment
$-\sum_i u_i$ at time one. Use the test determinant of the
three columns $u_i$, with a cutoff equal to one near zero.
Order the three ordinary factors first. In the volume on the
three successive difference triples, multiplying the ordinary
contractions by the closing volume gives
$-\overline{\det(u_1,u_2,u_3)}$ by exterior expansion.

For ordinary ratios $t_i$ set $\Psi=1+\sum t_i$. The precision
matrix on increments has entries $\delta_{ij}/t_i+1$ and inverse
$t_i\delta_{ij}-t_it_j/\Psi$. Pairing the two determinants by
matching Cartesian indices gives $3!\,2^3\prod t_i/\Psi$.
The ratios have logarithmic measure. Thus the ordered coefficient is
$$
 -\frac{48}{(2\pi)^3}\int_{[0,1]^3}\Psi^{-4}d^3t
 =-\frac8{(2\pi)^3}\sum_{j=0}^3\frac{(-1)^j\binom3j}{1+j}
 =-\frac2{(2\pi)^3}.
$$
For the independent series test the moment of $(4-\Psi)^j$ is
$(3^{j+3}-3\cdot2^{j+3}+3)/((j+1)(j+2)(j+3))$.
The [script](2026-12-14-forward-all.py) checks the determinant
pairing on 343 rational triples, the first 96 series terms with
the directed tail from (9), and both exterior identities above.
The [receipt](2026-12-14-forward-all.json) separates the exterior
sign from the positive cube integral including its factor 48.

~~~sh
python3 -B 2026-12-14-forward-all.py | cmp - 2026-12-14-forward-all.json
~~~
