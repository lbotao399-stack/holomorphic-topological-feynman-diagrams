# The algebra of integrated graviton charges at finite rank

There is a second extension besides the
[punctured-bulk extension](extension.md). It occurs on the
brane itself. Both have the same regular symmetry algebra after
removing the constant scalar and the unrestricted constant top
vector. They **do not admit a Lie comparison over this algebra
in either direction**. Different commuting pairs obstruct the
two directions.

We work in the perturbative relative $U(N)$ theory, $N\ge1$.
The inputs are integrated *single* gravitons of all lengths
at least two, with arbitrary polynomial tangent test functions.
We compute their quantum secondary brackets, as well as their
actions on all single-graviton generating forms. The calculation
uses the actual rooted secondary operation, without a marked
edge. It makes no assertion about comparing general multitraces
or about the unknown interacting quantum differential in the bulk.

## Charge convention

Keep the fivefold coordinates and odd vectors
$(x_a,w_i;v_a,\theta_i)$ of [the extension](extension.md).
Use left odd derivatives, $P=v_1v_2$ and
$$
 \Delta=\sum_a\partial_{x_a}\partial_{v_a}
           +\sum_i\partial_{w_i}\partial_{\theta_i},\qquad
 \Omega=\theta_1\theta_2\theta_3 P .
$$
For a homogeneous polynomial $F$ of degree $m\ge2$ in $(w,v)$
and parity $|F|$ define
$$
 E(F)=\operatorname{Sym} F(x,\theta,-\partial_\theta C,\partial_x C),
 \qquad
 J(F)=\frac1\tau\int d^3\theta\,\operatorname{Tr} E(F),
 \qquad \tau=\tfrac12 .                                          \tag{1}
$$
Here $C$ is the [ordered superfield](../../../sources/LLC_main.tex#L4772).
The $\theta$ on its argument is the same variable in (1).
Use graded symmetric ordering of matrix letters, equivalently
polarize powers of one even directional derivative of $C$
with odd parameters for the tangent directions. Thus (1)
gives precisely polynomially weighted coefficient extractions
of length $m$ gravitons. The $\theta$ integration extracts the
coefficient of $\theta_1\theta_2\theta_3$ on the left.

For an integrated charge take its local cohomology class and
then quotient by the two **total tangent derivatives**, which
differentiate both the test coefficients and all physical jets.
This is a vector space quotient. In particular one cannot
multiply a relation in the quotient by an arbitrary test
polynomial. All integrations by parts below are performed
on the full displayed densities. Derivatives of generating
operators can equivalently be moved to their polynomial tests.
The action of such a charge on a local operator is the rooted
bracket, with its full polynomial test at the first insertion.
The bracket of charges is obtained by taking the integrated
class of the result. The
[plane-wave construction and skew identity](../annular-handle/unmarked/regular-action.md#momentum-and-the-marked-jacobi-identity)
give this convention by coefficient extraction. A total derivative
at the first insertion has zero bracket, while at the second it
gives the total derivative of the answer. Thus both operations
descend. Odd parity in the shifted Lie algebra is $|F|$, since
(1) changes parity and so does the bracket.

## All orders

For length $p\ge2$ write $G_p=\operatorname{Tr}((dC)^p)/p!$,
where $d$ and the operator $I_A$ are as in
[the generating-form calculation](current-extension.md#faithfulness-on-the-angular-states).
The factorial on the generating form is included in this note.
With $A=\Delta F$, $B=\Delta H$ the answers are
$$
 \boxed{\begin{aligned}
   \{J(F),J(H)\}_{\mathcal I}&=(-1)^{|F|}J(AB),\\
   \{J(F),G_p\}_{\mathcal I}
      &=(-1)^{|F|+1} d I_A G_{p+m-2}.
 \end{aligned}}                                                   \tag{2}
$$
Only the tree contraction is needed, by the
[two-graviton vanishing theorem](../annular-handle/unmarked/protected.md#absolute-secondary-bracket).
In particular no positive correction to (2) is being discarded.
Two ordering facts will be used. The trace of a product of
two independently symmetrized blocks agrees with the trace
of the fully symmetrized product in cohomology. After polarizing
each block, commute the corresponding two directions of $C$
by the [two-direction primitive](../annular-handle/unmarked/regular-action.md#coincident-directions).
These exchanges preserve the span modulo exact terms even with
odd parameters. The second fact is that differentiating a
symmetrized matrix polynomial inside a trace gives the
symmetrized derivative, with the variation placed first by
graded cyclicity. Indeed fixing the varied slot leaves equal
multiplicities for all orders of the other slots.

Here is a direct sign derivation. Vary $C$ by an odd derivation
$\delta C=W$ with $W$ even. Use arbitrary compact formal
variations, meaning one first integrates all their derivatives
by parts. Passing the odd variation through $d^3\theta$ gives
$$
 \begin{aligned}
 \delta J(F)
 &=-\tau^{-1}\int d^3\theta\,
 \operatorname{Tr}\Big(
    \sum_a(\partial_{x_a} W) E(\partial_{v_a}F)
       +\sum_i(\partial_{\theta_i} W) E(\partial_{w_i}F)
                \Big)\\
 &=\tau^{-1}\int d^3\theta\,\operatorname{Tr}( W E(A)).
 \end{aligned}                                                    \tag{3}
$$
In the second equality second derivatives of $C$ cancel.
Two tangent derivatives multiply antisymmetrized $v$ derivatives,
two odd derivatives multiply symmetric $w$ derivatives, and
the two mixed terms occur with opposite signs. This argument
also holds inside the symmetric matrix ordering by the second
fact above.

For the normalization of the inverse pairing, let $S$ be an
ordered subset of the three odd coordinates, of size $s$,
and $T$ its ordered complement. Write $C_S$ for the coefficient
of the ordered monomial with the $\theta$ factors first and
$\epsilon(S,T)$ for the sign of concatenation. Use a normalized
color component. The
[inverse pairing](../../../sources/LLC_main.tex#L1563)
on $C_S,C_T$ is $(-1)^{s+1}\epsilon(S,T)$. Equation (3) gives
the left variational derivative of $J(F)$ at $C_S$ as
$(-1)^s\epsilon(S,T) E(A)_T$ in that component. Here
$\delta C_S=(-1)^s W_S$, and the color trace cancels $\tau$.
The first-argument derivative changes sides with sign
$(-1)^{(s+1)|F|}$. Moving the resulting operation through
$\theta^T$ gives the same sign. Thus the elementary rooted
replacement on $C$ is exactly $-E(A)$. This is a statement
about the tree contraction. In particular no identity on a
noninvariant matrix letter is needed in quantum cohomology.

On $G_p$ the replacement passes through $d$ with sign
$(-1)^{|F|}$. By $d^2=0$ one obtains
$$
 \frac{(-1)^{|F|+1}}{(p-1)!}\,
           d\operatorname{Tr}\big(E(A)(dC)^{p-1}\big).
$$
Exchange the two blocks **before** applying $d$.
Differentiating the normalized generating form $m-1$ times
in its differential variables gives precisely this joined
symmetric trace with denominator $(p-1)!$. The negative
derivative in $I_{w_i}$ accounts for the minus in (1).
For the first line of (2), the replacement in (1) for $H$
gives
$$
 \frac{1}{\tau}\int d^3\theta\,
 \operatorname{Tr}\Big(
 (-1)^{|F|+1}\sum_a(\partial_{x_a}E(A))E(\partial_{v_a}H)
       +\sum_i(\partial_{\theta_i} E(A))E(\partial_{w_i}H)
                 \Big).
$$
Integrate by parts with $|A|=|F|+1$, use the same Hessian
cancellation as in (3), and exchange the blocks. This proves
both identities.

## Exact kernel and the extra central charge

Let $\mathfrak s$ denote the divergence-free regular polynomials
of positive $(w,v)$ degree and polyvector rank at most four,
with bracket $[A,B]=(-1)^{|A|-1}\Delta(AB)$ and shifted parity.
The regular-symbol map of charges
$$
                              J(F)\longmapsto\Delta F             \tag{4}
$$
is well defined. Indeed a zero integrated class has zero local
action. For each homogeneous input degree the second identity
of (2) and [faithfulness](current-extension.md#faithfulness-on-the-angular-states)
then give $A=0$. To separate different homogeneous degrees use
central superfields and scale all their coefficients by the same
even scalar. The powers $p+m-2$ distinguish the summands.
Alternatively the ordinary classical coefficient of this test
suffices over power series, by applying it at each order.
The statement over Laurent coefficients follows as well by the
central-jet test on every coefficient. By (2) the map (4) is
a Lie homomorphism. The action on the generating series is
contragredient, with the minus of the angular action of (4).
For instance $F=\theta_i w_i^2 h(x)/2$ gives $J_i(h)$ from
[the quadratic test](current-extension.md), and (4) gives
$w_i h(x)$.

On polynomials of even-coordinate degree $n$ and polyvector
rank $r$, the anticommutator of $\Delta$ with multiplication by
$\sum x_a v_a+\sum w_i\theta_i$ is $5+n-r$. The multiplier
raises $(w,v)$ degree by one. Thus the map is onto and every
potential in its kernel is a divergence except possibly a
multiple of $\Omega$. But $J(\Delta H)=0$ already at the
density level modulo total derivatives. The Hessian cancellation
in (3) says $E(\Delta H)$ is exactly the sum of the total
derivatives of $E(\partial_{v_a}H)$ and $E(\partial_{w_i}H)$
in the corresponding coordinates. After the Berezin integral,
the former are relative graviton densities and the latter
integrate to zero.

The remaining charge is
$$
           J(\Omega)=\tau^{-1}\operatorname{Tr}
                         (\partial_1 c'\,\partial_2 c').
                                                               \tag{5}
$$
It acts trivially, but is a **nonzero integrated relative
class**. We prove this allowing arbitrary polynomial coefficients
in $x$. Evaluate on central ghost jets alone, killing all
quantum boundaries by the central test. Select the quadratic
part in the odd ghost. Two independent momenta $p,q$ record
the two sets of tangent derivatives by antisymmetric polynomials.
Each monomial must have positive degree in each of $p,q$
because the undifferentiated ghost is excluded. After dropping
a nonzero scalar factor the polynomial of (5) is
$p_1 q_2-p_2 q_1$. Total derivatives act by
$T_i=\partial_{x_i}+p_i+q_i$.

Suppose $T_1 R_1+T_2 R_2=p_1 q_2-p_2 q_1$ with both
$R_i$ vanishing at $p=0$ and at $q=0$. In the unrestricted
polynomial ring a solution is $(q_2,-q_1)$. Every solution
differs from this by $(T_2 S,-T_1 S)$: in highest momentum
degree the relation is the ordinary syzygy of the relatively
prime linear polynomials $p_1+q_1,p_2+q_2$. Subtract that
curl and descend, using $[T_1,T_2]=0$. At $p=0$ this forces
$S=-1$, whereas at $q=0$ it forces $S=0$, since
$\partial_{x_i}+q_i$ and $\partial_{x_i}+p_i$ are injective
on the corresponding polynomial rings by highest degree.
The values at the corner contradict each other. This proof
is coefficientwise in the coupling and the loop parameter.

## The two tests

The integrated charges give a one-dimensional central extension
of $\mathfrak s$. Its cocycle is particularly simple. Choose
the potential obtained from the anticommutator above for each
regular symbol. It has positive even-coordinate degree and
therefore has zero constant top coefficient. In the bracket
of two such lifts take the constant top coefficient of
$(-1)^{|A|-1}AB$ and multiply it by (5). This is the entire
central correction. It can occur only for two inputs of
$(w,v)$ degree one.

For the commuting pair
$$
                  A=\theta_1 v_1,\qquad B=\theta_2\theta_3 v_2
$$
the product is $\Omega$. The brane bracket is $-J(\Omega)$
for **every** choice of lifts. On the other hand both regular
symbols themselves are closed in the punctured bulk since
their products with $P$ vanish, and their bracket is zero.
A Lie map from the bulk charges to the integrated brane
charges inducing (4) on regular symbols is impossible.

Conversely take $A=w_1 x_1^2/2$ and $B=w_2 x_2$. Their product
has zero divergence and zero constant top term, so their brane
lifts commute. For nonzero flux their
[bulk lifts never commute](extension.md#splitting-and-failure-of-splitting).
This rules out the reverse Lie map as well. The two tests
continue to work with nonnegative formal corrections preserving
these leading operations. Taking the quotient by the respective
kernels of the regular-symbol maps still yields the common
algebra $\mathfrak s$. For the bulk take the inverse image of
this algebra among primary symmetry classes, so the independent
constant scalar has been left out.

## Replay

In this directory run `python3 -B integrated.py | cmp - integrated.json`.
The script uses the exterior engine from `current-extension.py`.
It tests the free scalar superfield with nonconstant components,
separate odd coefficients and both tangent coordinates. For each
of the 304 monomials in $\theta,w,v$ of lengths two and three,
the check perturbs the eight slots and their first jets
independently, takes left variational derivatives, restores the
inverse pairing and compares to $-E(\Delta F)$. It also tests the
generating-form rule at lengths two and three. The last three
rows give the two input lengths, number tested and number with
nonzero varied density in 408 charge compositions, retaining
the exact tangent derivative before quotienting.
