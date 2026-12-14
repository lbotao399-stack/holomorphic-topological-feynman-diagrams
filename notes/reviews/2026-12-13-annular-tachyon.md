# Independent polarization check of the transverse polynomial source

[Source calculation](../../explore/twisted-holography-N4/annular-handle/perpendicular/tachyon.md) ·
[Full matrix character check](2026-12-13-annular-perpendicular.md) ·
[Replay](2026-12-13-annular-tachyon.py) · [Receipt](2026-12-13-annular-tachyon.json)

## Selection and pairing

With $t$ one-way tags and $r$ external pairs, conservation of the
two auxiliary block labels gives $t\le r$. Closed runs cannot carry
a tag. Let $\ell$ be the loop number. For tags depending on at most
two normal linear coordinates, choose the third coordinate
orthogonal to their span. Its weight leaves $r+\ell\le1$.
For affine tags in all three coordinates the sum of the three
weight equations gives $3(r+\ell-1)\le t\le r$. Thus a tagged
interaction has $r=t=1$ and $\ell=0$ in either case. A second
independent test applies on the constant scalar slice. The sum of
the Taylor orders in each tangent direction must be $r+\ell-1$,
so that slice has the same restriction for any polynomial.
This last argument leaves open derivative contacts for unrestricted
higher polynomials of all three normal coordinates.

The compact row on holomorphic column modes pairs only with the
top tangent Koszul dual and the normal constant. Any remaining
positive coordinate power increases a character. So does omission
of a tangent contraction or addition of a normal exterior generator.
No increase can be compensated within that column. Thus the row
pairing agrees with coefficient extraction throughout the open line,
by the [unit pairing](2026-12-13-annular-perpendicular.md).
The odd column keeps its parity after every pair of a homotopy
and a perturbation. Its right multiplication by the tag has the
same positive sign as the constant mass. The inverse on the
contractible pairs expands with one minus per homotopy.

One can order the tree from the compact row. The non-root leaves
carry holomorphic representatives. Products on a subtree with only
self-morphisms stay in the chosen strict subalgebra. Its contraction
kills such products. Only the mixed line is then left. Inserting
the constant scalar ghost anywhere along that line next to a
homotopy kills the term by the contraction side conditions.
For a homogeneous tag of degree $d$ the normal weights require $d$
total exterior contractions. The line must return to its initial
exterior degree. This requires exactly $d$ homotopies, hence $d$
D3 letters of positive exterior degree. All are scalar letters.

## Polarization instead of ordered removals

Use $s_1,s_2,s_3$ as commuting bookkeepers and put
$G(s)=\sum_i s_i\gamma^i$. The spatial contraction on the
single linear form $\sum_i s_iw_i$ keeps the matrix word on one
color line. For its $d$th power only $G(s)^d$ can occur. In
fact one can rotate a nonzero linear form to one coordinate
and then use the normal character. No internal disk scalar
trace is produced on this open line. The coefficient is fixed
already at color rank one, using the ratio between the moved
tag and the unit tag. The differential with the scalar added
places that rank-one support at $w=-\gamma$. Consequently
$$
 \sum_{|\alpha|=d}\frac{d!}{\prod_i\alpha_i!}s^\alpha Y_\alpha
 =(-G(s))^d.
$$
This determines every matrix coefficient by polynomial equality.
A finite-size formula for all the coefficients together is
$$
 \sum_\alpha\frac{|\alpha|!}{\prod_i\alpha_i!}s^\alpha Y_\alpha
 =\frac{\operatorname{adj}(1+G(s))}{\det(1+G(s))}.
$$
Here the determinant has constant coefficient one. All entries
are formal series in commuting variables, and this formula makes
no commutation assumption on the three matrices.

For the source example take $E=e_{12}$ and $F=e_{21}$. Then
$(sE+tF)^2=st\,1$. The right side becomes
$(1-sE-tF)/(1-st)$, so
$$
 Y_{10}=-E,\qquad Y_{01}=-F,\qquad
 Y_{11}=\tfrac12\,1,\qquad Y_{21}=-\tfrac13 E.
$$
Using the transposed flavor matrices of the source gives the four
leading principal minors of six times the mass matrix as
$18,288,6192,164664$. Its determinant before scaling is
$164664/6^4=2287/18$. The fixed word choice instead gives
$Y_{11}=EF$ and $Y_{21}=0$, with unscaled minors $4,7,32,116$.
The difference is present off shell.

## Finite and quantum checks

The [program](2026-12-13-annular-tachyon.py) evaluates the transferred
words on three noncommuting traceless integer matrices of size three.
Independently it evaluates the matrix powers at $(1,x,y)$ for all
nonnegative integers $x+y\le d$. This triangular set determines a
polynomial of degree at most $d$. Vanishing at $y=0$ first forces
divisibility by $y$, then at $y=1$ by $y-1$, and so on until the
degree is exceeded. Through degree eight this checks 9,841 ordered
terms at 165 grid points and all 1,485 matrix entries.

A quantum contact with two or more differentiated superfield slots
on the exponential alone has at least two odd generators from each
slot. There are only three in all. The ghost and scalar inputs
therefore admit no such contact. At order zero the matrix polynomial
transforms by conjugation on the color blocks, canceled by the two
endpoint transformations. The mass contains no antifields and has
zero point Laplacian. These checks apply to the marked source with
the given charge prescription. A contact with an additional
observable can use other letters.

~~~sh
python3 -B 2026-12-13-annular-tachyon.py | cmp - 2026-12-13-annular-tachyon.json
~~~
