# The quantum point operation at pure flux on the puncture

Use the flat minimal fivefold theory in the
[local construction](../../iib-bcov/operator/fusion-general/induction.md).
Restrict its holomorphic jet operations to the complement of the
brane. Expand at **pure flux** $NF$, where $N$ is the flux number,
$P=v_1v_2$ is the tangent bivector, and
$$
        F=P U,\qquad U=-2s^{-3}\iota_{\bar E} d^3\bar w,\qquad
        s=\sum_i w_i\bar w_i .
$$
Here $x_1,x_2$ are tangent coordinates, $w_1,w_2,w_3$ normal
coordinates and $\bar E$ the barred normal Euler vector. Use
[the symmetry signs](extension.md). We take the original point
operations on local polynomials of field fluctuations and their
holomorphic jets, with the usual graded product. Field length
counts fluctuation factors, including descendant letters. Let
$I^a$ consist of sums of length at least $a$.

**Theorem.** At genus $g>0$ the local point differential sends
$I^a$ into $I^{a+2g}$ for $a\ge1$. On single letters it is zero
through output length three. Consequently modulo $I^4$ the full
quantum differential is exactly the classical one expanded at
the same flux. In particular the unary and binary Taylor
operations on fields have no correction at any genus. The
two-flux [symmetry extension](extension.md) and the
[commuting-current obstruction](current-extension.md) therefore
persist for these operations.

The cutoff is sharp. At nonzero flux the genus-one failure of the
product rule on a scalar and a vector coordinate has a nonzero
length-four coefficient on four *closed* fluctuation inputs.
At that length its barred-degree-two values and their normal
derivatives already realize every finite principal Laurent
monomial in the three normal variables. In particular the
point differential modulo $I^5$ cannot be conjugated to a
derivation by an invertible multiplicative change of variables.

We use no dynamical brane vertices. The result concerns the Taylor
operations on fields and the actual product differential in this
punctured theory. It does not assert that all operators on
products reduce to an algebra of classical symmetries, or exclude
a comparison that changes the source or includes other degrees
of freedom.

## Length with an arbitrary point insertion

Use a connected local operation of graph loop number $h$, with
one insertion of length $r$ and $4h+1$ interaction vertices.
The number of edges is $5h+1$ by the
[marked degree count](../../iib-bcov/operator/README.md#graph-degree).
If $k$ insertion letters are hit and the vertex genera sum to
$g-h$, the number of new external legs is
$$
 2(g-h)+3(4h+1)+l-2(5h+1)+k=2g+1+l+k,
$$
where $l$ is the sum of descendant levels on the interaction
legs. Only primary legs propagate. At pure flux at most one
new leg can be filled by the background. All its holomorphic
derivatives are normal $(0,2)$ forms with the same tangent
bivector, so any two have zero exterior product in three
barred normal directions. This argument uses locality and
full exterior multiplication, also for derivative vertices.
Operators are in normal order: all other insertion letters
remain fluctuations. Equivalently translate the variable by
the fixed flux in the coefficients of the point differential.
If $b=0,1$ backgrounds are used, the output length is
$$
                  r+2g+1+l-b.                                      \tag{1}
$$
Free coincident contractions of holomorphic point jets are
zero by the [diagonal kernel](../../iib-bcov/operator/README.md).

The flux is closed for the free equation on the complement.
All nonlinear interaction terms on flux alone vanish by the
same form-degree test. Hence the classical differential also
preserves the length filtration and has no constant variation.
For $r=1$ a positive graph loop would force a bridge at the point
and thus a zero heat cofactor. At $h=0$ the one edge joins the
point to one interaction. For genus one and $l=0$ the normalized
primary five-field vertex is zero, since five conserved covectors
span fewer than five dimensions. All other positive-genus
contributions on a single letter have length at least four by
(1). For $r\ge2$ that bound follows immediately. Constants have
zero variation. This proves the first assertion on the whole
quotient, including arbitrary finite input jets.

In particular on primary divergence-free fluctuations the unary
operation is $\bar\partial+t\Delta+N[F,-]$, with $t$ the descendant
parameter. The binary operation on two such inputs comes from
the cubic alone, giving the Schouten operation with the signs
of [the extension](extension.md). A classical vertex containing
a descendant needs a descendant input, since neither the
background nor the propagator supplies it. The same statements
apply coefficientwise to formal quantum inputs. For example
the commuting brane currents whose regular symbols are
$x_1^2 w_1/2$ and $x_2 w_2$ still have the unavoidable angular
term $N^2 dx_1\,d\theta_3/2$ in the stated lift convention.
At fixed flux the coefficient of genus zero alone rules out
formal bracket-preserving lifts with the specified action on
single gravitons. More strongly, there is no deformation of
the field operations in these two arities from any of the
positive genera in the flat bulk solution.

## The first product correction

Let $\phi$ be the primary scalar coordinate and $\mu^1$ the
coefficient on the **left** of $v_1$ in the primary vector.
Use an odd parameter $\eta$ on the left. At the marked point
evaluate the square of the even primary superfield divided
by two with only its $v_1$ coordinate set to $\eta$, all
others zero. This equals $\phi^2/2-\eta\phi\mu^1$. After the
odd differential the coefficient of $\eta$ is the differential
of $\phi\mu^1$. The background and its holomorphic derivatives
have neither scalar nor vector part there.

At genus one, length four and on primary fluctuations, (1)
forces $l=0,b=1$ on this two-letter test. The only operation
left is the marked hexagon with two hits. For a direct sign
calculation translate every odd variable at a bulk vertex by
the same $\eta$ in direction one. All six edge tensors depend
on differences. Berezin translation leaves the five traces
unchanged. The term linear in $\eta$ on the flux vertex comes
from $(v_1+\eta)v_2 U$, giving the vector $v_2 U$. The four
scalar inputs are unchanged. This reduces the problem to the
[fully polarized square hexagon](../../iib-bcov/operator/README.md#the-local-operator-phi22).
Use the coefficient of the product of four distinct scalar
wave parameters. There is no extra factor of five because
the five polarized labels already include the position of
the vector. In the ordered coordinate volume, for covectors
$p_1,\ldots,p_4$ and $q$, the stripped symbol is
$$
       \frac{N}{24}\det(p_1,p_2,p_3,p_4,q)^2
                         (p_1+p_2+p_3+p_4+q)(v_2).                   \tag{2}
$$
Use $q$ as holomorphic derivative on $U$ and $p_i$ on the
corresponding scalar function. The physical prefactor for (2)
is $-\lambda^2/(2\pi i)^5$ in the closed string coupling $\lambda$.
This is a product-rule defect: the single-letter contributions
times the spectator have length at least five.

For a closed test take the [primary lifts](extension.md#explicit-lift)
of the four scalar polynomials in order
$$
        x_1^2 w_3/2,\qquad x_2^3 w_3/6,\qquad
        w_1^2/2,\qquad w_2^2/2 .
$$
Each has positive normal degree. Every lift correction has
positive barred degree, so it cannot enter the barred-degree-two
part, which already contains the flux. Evaluate at $x_1=x_2=0$.
The two determinants must use the two tangent directions
on the first and second labels. The extra derivative in
direction two must act on the second. The third and fourth
labels require normal directions one and two, leaving
direction three on the flux. This gives exactly
$$
 \frac{N}{24}\,w_3^2\partial_{w_3}^2 U
            =\frac{N}{2}\frac{|w_3|^4}{s^2}\,U.                     \tag{3}
$$

In normal Dolbeault cohomology multiplication by $w_i$ kills
$[U]$, since $w_iU=\bar\partial a_i$ by the angular identities.
Commuting $w_3$ twice through the derivatives in (3) gives
$N[U]/12$. Equivalently the radial residue averages the second
moment of one uniform simplex share, equal to $1/6$. For an
arbitrary triple $\alpha$ of nonnegative integers take the
corresponding total normal derivative of the two-letter point
polynomial. Holomorphic translation invariance of the original
operation differentiates (3), **including** the fixed background
after substitution. Its scalar and vector letters have no
background shifts. This gives
$$
    \frac{N}{12}[\partial_w^\alpha U]
       \longleftrightarrow
    \frac{N}{12}(-1)^{|\alpha|}\prod_i\alpha_i!
                           \prod_i w_i^{-1-\alpha_i},
$$
normalizing the residue of $U$ to one. The displayed classes
are independent by pairing with the monomials $w^\beta$.
These are normal Dolbeault values of a cochain calculation.
No assertion about survival of the two-letter observable in
the cohomology of the whole quantum differential is needed.

## The highest differential order on the puncture

**Theorem.** For each $g\ge1$ the genus-$g$ part of the point
operation has differential order exactly $g+1$ at pure flux.
At this order it attains the minimum length $3g+1$ allowed by
(1) on $g+1$ letters. On **closed regular lifts**, at this
minimum length, the normal Dolbeault values of its scalar and
tangent-vector symbol span the entire finite principal part
space for $N\ne0$. The statement holds even if one requires
the tangent-dependent inputs to vanish to arbitrarily high
normal order before lifting.

Here and below the principal part space is the linear span
of the Laurent monomials in (3) and its derivatives, with all
three exponents strictly negative. This statement concerns
the values of the multilinear operation, with the marked
letters allowed to carry holomorphic derivatives. It is
distinct from the [unshifted scalar order bound](../../iib-bcov/README.md#the-highest-number-of-scalar-letters-differentiated).
That bound by itself gives neither a flux contribution nor
any nonzero residue.

### Isolating the operation

For a product of $g+1$ letters take the successive graded
commutators of the genus-$g$ point operation with multiplication
by each letter, and apply to the unit. Extend linearly, including
the numerical coefficients in the product. This retains exactly
the graphs hitting every marked factor. Indeed each spectator
allows the two terms in its commutator to cancel. Equivalently
use an even superfield with auxiliary parameters and extract
their coefficients after the commutators.

Deletion of the point leaves a connected graph for a nonzero
density. Otherwise an independent common rescaling in each
component including its attached spokes fixes all the currents.
The projective Jacobian then vanishes. Additional holomorphic
derivatives only multiply the density. Thus $k\le h+1\le g+1$ by
the cycle count, proving the upper bound. Equality requires
$h=g$ and a tree after deletion. At length $3g+1$ equation (1)
requires only classical cubics, all primary, with one flux.
There is no higher-genus interaction ambiguity. As for the
square, use only the barred-degree-two part on the lifts. This
selects the original scalar functions on all the other inputs.

Write $Z_\eta=\phi-\eta\mu^1$. Take a nonnegative integer $m$
and use
$$
             \frac{Z_\eta^g\,\partial_{w_1}^m Z_\eta}{(g+1)!}.
$$
The coefficient of $\eta$ after the odd operation gives the
symbol tested on
$$
 \frac{g\phi^{g-1}\mu^1\partial_{w_1}^m\phi+
            \phi^g\partial_{w_1}^m\mu^1}{(g+1)!}.                   \tag{4}
$$
As above, translate all odd variables together. The one flux
becomes the vector $N v_2 U$. The marked derivative is the
uniform average over differentiating one of the $g+1$ incident
ends $m$ times. There are $g!$ assignments of the remaining
letters for each choice, and all differentiated ends use the
same shift. On holomorphic waves the multiplier on a chosen
end is the corresponding incoming momentum component raised
to $m$. We use even $m$, so the edge orientation is immaterial.

### An exact family

Strip the common factor $N(-1)^g\lambda^{2g}/(2\pi i)^{5g}$.
Use distinct labels even for coincident inputs, taking the
coefficient of the product of their parameters. Take $2g$
positive even integers $d_i$ and put $m=\sum_i d_i$.
Fix $0\le j\le 2g$ and set $z=x_1+w_3$. Use the following
$3g+1$ scalar inputs, always with the closed lifts of
[the extension](extension.md#explicit-lift).

| Labels | Scalar |
|---|---|
| $1$ | $z^{2+j}w_1^{d_1}/(2+j)!$ |
| $2$ through $g$ | $z^2w_1^{d_i}/2$ |
| $g+1$ through $2g-1$ | $x_2^2 w_1^{d_i}/2$ |
| $2g$ | $x_2^3 w_1^{d_{2g}}/6$ |
| $2g+1$ through $3g$ | $w_1^2/2$ |
| $A$ | $w_2^{2g}/(2g)!$ |

At $x_1=x_2=0$ the normal class of (4) is
$$
 \boxed{\displaystyle
       (-1)^j\binom{2g}{j}\,L_g(d_1,\ldots,d_{2g})
                       [\partial_{w_3}^{2g-j}U],
       \qquad L_g(d_1,\ldots,d_{2g})\in\mathbb Q_{>0}.}             \tag{5}
$$
In particular $j=2g$ yields $[U]$ itself. To generate arbitrary
normal derivatives take total derivatives of the original
marked polynomial as for (3). On the top symbol this amounts
to distributing derivatives among all marked ends. Their
currents sum to the total incoming momentum, so this operation
differentiates the entire answer.

We give a finite rational evaluation rule for $L_g$. Use the
[three-plane reduction](../../iib-bcov/README.md#arbitrary-scalar-momenta-in-a-three-plane)
at **fixed resistances**, before averaging voltages. The
first $3g$ wave covectors lie in the plane with basis
$dz,dx_2,dw_1$. Suppressing these bivalent vertices removes
one column per wave from the current determinant by adjacent
column differences. Each removed column is the edge cycle
column tensored with its own covector. The other two directions
come from $A$ and the flux vertex $B$. In each determinant
there are $g$ copies of the five-dimensional volume. As $B$
has only normal derivatives, $A$ uses $dw_2$ and the plane
already contains $dw_1$, the only surviving component of $B$
is in direction $dw_3$. This also explains why tilting
$dx_1$ to $dz$ changes no determinant factor. The voltage at
$B$ pairs the vector with the tangent components of the scalar
momenta.

Each suppressed wave supplies exactly two derivatives in the
squared determinant. The $g$ labels in $w_1^2/2$ must fill
the $dw_1$ directions in both copies. This leaves one $z$
derivative per copy on each of the first $g$ labels and one
$x_2$ derivative per copy on the next $g$. The extra derivative
from the vector voltage must hit label $2g$ for a nonzero
answer at zero tangent position. The three groups therefore
occupy independent cotrees, with one label per deleted edge
in each group. Each admissible reduced incidence determinant
has square one. The scalar factors left over are
$w_3^j/j!$ and the $2g$ powers $w_1^{d_i}$.
The flux supplies $\partial_{w_3}^{2g}U$.

For clarity, at this stage the only reduced graph is the fan
with path $A=0,\ldots,g=B$ and a spoke from each vertex to the
marked ground. This is the [fan argument](../../iib-bcov/README.md#an-exact-matrix-element-of-the-scalar-differential-at-every-loop-order).
A loop or parallel pair kills the two-direction determinant.
The $g+1$ ground edges then meet distinct vertices. Deleting
the ground leaves a tree of maximum degree two with the two
specified endpoints. The added multiplier on a marked end
cannot restore a zero minor.

Separate the ground ends and put boundary value one at the
chosen end and zero at all the others. Write $u$ for harmonic
interpolation on the network. For an interior unit source at
$i$ the fraction of current through the chosen end is $u_i$,
by summing the discrete Green identity against this harmonic
function. Both $u$ and the unit-source voltage $G_B$ with all
ends grounded interpolate linearly on edges, including at
added subdivision points. The marked derivative thus acts by
$$
 \left(u_B\partial_{w_1,B}+
          \sum_{i=1}^{2g}u_i\partial_{w_1,i}\right)^m
$$
on the remaining factors. In normal cohomology move the powers
of $w_1$ past the derivatives of $U$. Equivalently, extract
$m!$ times the coefficient of $t^m$ after translation of each
factor by its own $t u_i$. Since
$(w_1+t u_B)[\partial_{w_3}^{2g}U(w_1+t u_B)]=0$,
the answer gains exactly
$$
                    m!\prod_{i=1}^{2g}(u_i-u_B)^{d_i}.              \tag{6}
$$
The extra $w_3^j/j!$ gives the signed binomial in (5) by the
same commutation. The tilt is essential to reaching the
undifferentiated class in this family.

### Evaluation and sign

Use the prefix resistances $R_i$, chain lengths $S_i$ and
spokes $T_i$ of the fan. Put $R_0=T_0$,
$R_{i+1}^{-1}=T_{i+1}^{-1}+(R_i+S_i)^{-1}$ and $R_g=1$ to
fix the scale. Use
$l_i=R_i/(R_i+S_i)$ and $b_i=T_{i+1}/(R_i+S_i+T_{i+1})$.
With $e_i$ the boundary value of spoke $i$, form
$$
 a_0=e_0,\quad a_{i+1}=b_i a_i+(1-b_i)e_{i+1},\qquad
 u_g=a_g,\quad u_i=(1-l_i)a_i+l_i u_{i+1}.
$$
These are series and parallel elimination followed by
back-substitution. At vertex $i$ the voltage is
$G_{Bi}=\prod_{h=i}^{g-1}l_h$, with voltage zero at the ground.

For each group select a cotree independently with probability
the product of its deleted lengths divided by the sum of these
products. Assign the labels uniformly and distribute their
positions independently uniformly on those edges. This follows
by summing ordered subdivisions over all orders on each edge.
The three normalizing sums cancel three Kirchhoff factors in
the heat integral. Write $\mathbb E$ for these choices and the
uniform choice of the distinguished ground end. Then
$$
 L_g=(g!)^3 m!\int_{[0,1]^{2g}}
 \mathbb E\left[G_{B,2g}\prod_{i=1}^{2g}(u_i-u_B)^{d_i}\right]
 \prod_{h=0}^{g-1} l_h^{2(g-1-h)}b_h^{2h+1}(1-b_h)^2\,dl_h\,db_h.  \tag{7}
$$
Inside the expectation the indices denote label positions.
The measure is the two-component fan density in the linked
calculation. It is positive in the interior. For the end
on the spoke at $B$, the voltage $u_B$ is strictly between
zero and one. Along the path from $A$ to $B$ the values are
strictly increasing by the prefix formula. Thus interior
points of **every** edge differ from $u_B$ in this case,
and $G_{B,2g}>0$. All other choices give nonnegative values
since the exponents are even. This proves strict positivity.

For rationality, let $D_h$ be the number of deleted edges
of the prefix through $h$ minus $h$, and let $s_h,t_h$
indicate deletion of the next chain edge and next spoke.
A spanning tree restricts on the prefix to a tree or two
components separating its last vertex from ground. Hence
$0\le D_h\le 1-s_h$. Substituting the split lengths in each
cotree probability gives the product over $h$ of
$$
 l_h^{D_h}(1-l_h)^{s_h}
 b_h^{1-D_h-s_h}(1-b_h)^{1-t_h}.
$$
Indeed $R_h=l_h R_{h+1}/b_h$ and the Kirchhoff normalization
is $\prod_h R_{h+1}/(b_h(1-b_h))$. All position and split
integrals in (7) are now polynomial moments. This proves (5)
with an exact finite computation at any genus.

### Reproduction

For all $d_i=2$ the first three reduced coefficients of $[U]$
are
$$
 \frac{13}{1260},\qquad
 \frac{30829}{6174630},\qquad
 \frac{223241257516777}{7724790437364000}.
$$
[Direct enumeration](fan.py) visits all 3, 8 and 21 cotrees
respectively. On a deleted edge with endpoint differences
$x,y$ from $u_B$ it uses $(x^2+xy+y^2)/3$. With endpoint
voltages $p,q$ the distinguished label uses
$[p(3x^2+2xy+y^2)+q(x^2+2xy+3y^2)]/12$.
The [independent review](../../../notes/reviews/2026-12-14-flux-quantum.md)
checks the calculation. The [hexagon replay](quantum.py)
also contracts the two separate root choices in the exterior
algebra and tests 455 normal derivatives.

Run here with Python and python-flint.

~~~sh
python3 -B quantum.py | cmp - quantum.json
python3 -B fan.py | cmp - fan.json
~~~
