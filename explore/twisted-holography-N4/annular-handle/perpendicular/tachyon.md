# A polynomial tachyon at a transverse intersection

The [ordinary Koszul tree argument](all_tags.md) below extends the
one-compact-root calculation to every three-variable polynomial at
tree level and to all quadratic tags in the local loop prescription.
It gives a strict weighted degree criterion at higher degrees.

Use the [transverse brane pair and point measure](README.md).
Keep a single off-diagonal auxiliary background from the odd to
the even summand. Its coefficient is an even matrix polynomial
$m(w)=\sum_\alpha m_\alpha w^\alpha$ in the normal coordinates.
The block has square zero. Allow either of the following classes.

* All coefficients have support on a common two-dimensional space
  of linear forms in $w$, with arbitrary polynomial degrees.
* The polynomial is affine in all three coordinates.

In the first case take orthonormal coordinates on that space.
Color and flavor matrices need not commute among themselves.
They act on separate factors. For a multi-index $\alpha$ of
weight $d=\sum\alpha_i$, set
$$
 Y_\alpha=
 \frac{(-1)^d\prod_i\alpha_i!}{d!}
 \sum_{\substack{(i_1,\ldots,i_d)\\
        \#\{j:i_j=s\}=\alpha_s\ \text{for all }s}}
     \gamma^{i_1}\cdots\gamma^{i_d},\qquad Y_0=1 .
$$
The sum contains each distinct ordered word once.
The marked action and integrated source in this prescription are
$$
 S_{\rm pt}+\bar\psi M\psi,\qquad
 M=\sum_\alpha m_\alpha^{\mathsf T}\otimes Y_\alpha,\qquad
 \left.\int e^{S_{\rm pt}+\bar\psi M\psi}\right|_{u=\bar u=0}
 =\det M .
$$
Here $S_{\rm pt}$ is the previously derived constant-ghost coupling.
The transpose follows from the auxiliary arrow order. The sign
of the moving coordinate is fixed by using the total holomorphic
differential $d_K+C$ on the D3 stack. A commuting scalar $\gamma$
therefore puts the zero of the Koszul complex at $w=-\gamma$.

The source is quantum closed in every order. The coefficient formula
is an off-shell ordering statement. Terms with more than one pair
of mixed arrows are excluded below for the two specified classes.
For unrestricted higher polynomials of three normal variables the
same calculation gives the single-pair term. We make no assertion
here that it exhausts that larger problem.

## 1. Counting the possible point terms

Use a coordinate-equivariant cyclic transfer with the spatial unit
preserved, and take the Chan–Paton factors through the contraction
as identity factors. For a connected local graph with $r$ mixed
pairs, $t$ tags and loop number $\ell$, one has
$$
 t\le r .
$$
Indeed each tag changes the auxiliary block label in the same
direction. A closed auxiliary index line with only such changes
vanishes. Every open run needs an endpoint of each orientation
and permits at most one tag. Equivalently use the diagonal
auxiliary rotations. Their net weight from $t$ tags must be
balanced by the external arrows. Internal inverse pairings are
neutral.

If $d_j$ is the total number of $w_j$ factors from the tags and
$k_j$ counts the corresponding odd D3 contractions, the normal
character equations of the [point calculation](README.md#2-what-can-couple-at-the-point)
become
$$
 d_j-r-k_j=\ell-1 .
$$
In the two-direction case one $d_j$ is zero, forcing $r=1,\ell=0$
for any term with endpoints. In the affine case
$3(r+\ell-1)\le\sum_j d_j\le t\le r$, with the same consequence.
A term with a tag must have endpoints. Thus only one tag and one
mixed pair can occur. The tangent character forces zero tangent
jet orders. The remaining calculation is a tree calculation.

## 2. Eliminating the nonzero mixed modes

Here is an explicit transfer fixing the spatial units and the
ordering. Write $K_z$ and $K_w$ for the tensor products of the
two and three coordinate Koszul complexes, respectively.
The column complex from the auxiliary sheaf to D3 is
$K_z^\vee\otimes K_w$ before adding the matrix factors. The
reverse complex with compact dual representatives pairs with it
by the trace of the [one-coordinate calculation](README.md#1-compact-mixed-strings-and-the-scale-of-the-trace).
The mixed action with two arrows is bilinear in this pair. Place a
root on the row end. On this line the D3 fields multiply on the
left, and the auxiliary tags on the right. This is the three-term
matrix expansion of the cyclic kinetic term and cubic. For a column
of total odd degree the perturbation of its differential is
$$
 \delta(\Psi)=C\Psi+\Psi m .
$$
As a differential on morphisms the right term before specializing
the parity is $-(-1)^{|\Psi|}\Psi m$. The two-point normalization
and the order of the coefficients at the ends give the same
positive mass term as in the constant-tag calculation.

Represent the D3 cohomology by multiplication by $z$ and the
contractions $\theta_i=\partial_{e_i}$ on $K_w$.
These form a strict subalgebra of the endomorphism complex.
The auxiliary polynomial tags are also strict representatives.
In a transferred tree a bare subtree made only from such letters
vanishes after the first homotopy on a product in the chosen
subalgebra. More explicitly one can use the Koszul contraction in
the ordered basis of multiplication operators followed by
contractions. The internal differential pairs exterior
multiplication by $e_i$ with $w_i$ and kills the contractions.
It is the ordinary Koszul differential on the multiplication
factor. Thus the homotopy kills the chosen pure products and is
equivariant and unital. Rooting on the row leaves just the open
line of mixed operators. This argument uses full matrix
multiplication on each disk, before making a traceless restriction.

On $K_w$, put $d_w=\sum_i w_i\partial_{e_i}$ and use
$$
 h_w(w^\alpha e_J)
  =\frac{\sum_i\alpha_i w^{\alpha-e_i^{\rm multi}}
                           e_i\wedge e_J}{|\alpha|+|J|}.
$$
Here $e_i^{\rm multi}$ subtracts one from the $i$th exponent.
The homotopy is zero on the constant. Its anticommutator with
$d_w$ gives the identity minus extraction of the constant by
the Euler degree formula. Its square is zero. On $K_z^\vee$
use the dual Koszul contraction with cohomology the top constant.
Take the tensor contraction, namely the first homotopy tensored
with the identity plus its cohomology idempotent tensored with
$h_w$. Write $I,P,h$ for inclusion, retraction and homotopy.
Then $hI=Ph=h^2=0$. On the spatial representatives used here
the first factor is already the top constant of degree two, so
the only homotopy in a nonzero term is $h_w$ with no extra sign.
One may use a noncompact column representative here, pairing it
with a compact row at the root. In fact the compact row pairs with precisely the retraction $P$.
The two tangent characters require the top dual monomial and
no positive tangent powers. Each normal factor of the row
already supplies its inverse character, so all positive powers
of $w$ and all exterior multiplication factors $e_i$ are excluded.
Only the constant column remains, with pairing one.

The effective bilinear is computed by the Schur complement
$$
 P\delta(1+h\delta)^{-1}I .
$$
Indeed split the contractible modes into boundaries and their
partners on which the differential is an isomorphism onto the
boundaries. For the column keep the partner variables and for
the row the dual boundary variables. The row equation on this
pair is $\Psi_{\rm ac}=-h\delta(I\psi_{\rm res}+\Psi_{\rm ac})$,
where $\psi_{\rm res}$ denotes the retained column. Substitution
in the retained row gives the formula. Equivalently the physical
homotopy and its transpose on the dual line are used together.
This is a formal tree expansion of a bilinear action. It does
not require the perturbed differential to square to zero on
arbitrary off-shell values of the D3 scalars.

The spatial identity acts trivially in every term involving a
homotopy directly on either end of it, by $hI=Ph=h^2=0$ and
graded commutation through its coefficient. Thus the constant
ghost can occur only in its bare cubic. Every other D3 insertion
has positive exterior degree. A tree with one tag of degree $d$
has total D3 exterior degree $d$ by the normal character. In a
term with $j$ D3 insertions and one tag there are $j$ homotopies.
Balancing their degree against the $d$ D3 contractions to return
to the constant forces $j=d$. Hence each D3 insertion is a
single $\theta_i\gamma^i$.

## 3. Ordered coefficient and the sign of movement

The first map acting on the column must be right multiplication
by the tag, since a contraction kills the spatial unit. On the
normal polynomial thus produced the next step is
$$
 -\sum_i\theta_i\gamma^i h_w(w^\alpha)
  =-\frac1d\sum_i\alpha_i\gamma^i w^{\alpha-e_i^{\rm multi}} .
$$
The column after this step again has no $e$ factor. Repeat until
the polynomial is constant. A chosen sequence of removals has
weight $(-1)^d\prod_i\alpha_i!/d!$. The matrix order is reversed
because the new D3 field multiplies on the left. Reversal permutes
the full set of words, proving the formula for $Y_\alpha$.
The color products are actual matrix products throughout.

A second sign test is available on commuting constant displacements.
In a scalar D3 eigenline the Koszul differential now contracts
against $w_i+\gamma^i$. Its cohomology is the reduced point
$w=-\gamma$. The ratio of the trace pairing with a tag to the
same pairing with the unit tag is its value there. This ratio
cancels any choice of dual bases. It gives exactly the scalar
specialization of the ordered formula. The full formula also
follows by equivariance on each homogeneous polynomial degree.
The pure power of a single linear form gives the same power of
the corresponding single matrix by the open-line order. Such
powers span the symmetric tensors over characteristic zero.

## 4. Quantum equation

Give the mass tag its stated external value and set the other
auxiliary tags to zero. Write $V=\bar\psi M\psi$.
The constant-ghost transformation of the scalars is the adjoint
one. Thus $M$ transforms by the same commutator and
$(Q_0+c^A L_A^{\rm aux})V=0$. Since $V$ contains no antifields,
$\Delta e^V=0$. Every positive-order physical contact on
$e^{S_{\rm pt}+V}$ would have at least two differentiated
slots among the undifferentiated gauge ghost and scalars. Each
such superfield derivative brings at least two exterior
generators at the common odd coordinate. Their product is zero.
Combining this with the point identity gives exactly
$$
 (Q+\Delta)e^{S_{\rm pt}+V}=0 .
$$
In particular this one-way tag does not have the diagonal
character anomaly of arbitrary constant auxiliary matrices.
With the unit Berezin orientation the integral is the displayed
determinant. At actual color rank $N$ the integral selects
$V^{kN}/(kN)!$, since the other powers cannot saturate the
$kN$ rows and the $kN$ columns. A nonzero term at this degree
uses all the odd generators. It has the determinant characters
of both flavor actions. This assertion is after ordinary finite
matrix evaluation and does not identify each formal power with
a relative chain in the free meson presentation.
This computation concerns the source itself.
Contacts of its product with further operators need not vanish.

## Noncommuting example and exact checks

Take $N=k=2$, $\gamma^1=e_{12}$, $\gamma^2=e_{21}$, and
$$
\begin{aligned}
 m={}&\begin{pmatrix}2&1\\-1&3\end{pmatrix}
   +w_1\begin{pmatrix}1&2\\1&0\end{pmatrix}
   +w_2\begin{pmatrix}1&0\\1&1\end{pmatrix}\\
 &+w_1w_2\begin{pmatrix}2&-1\\0&3\end{pmatrix}
   +w_1^2 w_2\begin{pmatrix}0&1\\1&2\end{pmatrix}.
\end{aligned}
$$
The two mixed monomials yield $1/2$ times the identity and
$-e_{12}/3$. Thus
$$
 M=\begin{pmatrix}
 3&-1&-1&-4/3\\
 -1&3&-1&-1\\
 1/2&-7/3&9/2&-2/3\\
 0&1/2&-1&9/2
 \end{pmatrix},
 \qquad \det M=\frac{2287}{18}.
$$
Placing all the first matrices before all the second ones instead
would give $116$.

[Program](tachyon.py) · [Receipt](tachyon.json)

~~~sh
python -B tachyon.py | cmp - tachyon.json
~~~

The program checks both square-zero identities and the
Koszul contraction identity on all 1,320 basis vectors through
polynomial degree eight. It then multiplies contractions and
homotopies on all 165 monomial tags, testing all 9,841 ordered
coefficients, including 511 in two variables. For the example
it expands the odd exponential, compares the result with the
permutation determinant, and tests infinitesimal gauge variation
by all four matrix units.
