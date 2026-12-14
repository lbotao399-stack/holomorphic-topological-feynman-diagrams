# Five lengths without a triangle

On the remaining six cubic cores take the three edges at vertex
zero and the two further edges at its first neighbour. The
[tripod](tripod.md) and the rule below integrate all five lengths.
The thirteen scalar integrals on these six cores now have
**nine-dimensional formulas** as do the [twenty on the other
eight cores](five_lengths.md). This treats every six-loop term of
[the core reduction](core.md).

Each word in this rule has length at most three. Each word uses
a curve of genus at most **five**, and each individual differential
can be taken from a curve of genus at most **one**. These are
upper bounds. A single field containing the letters of *all* words
is unnecessary. We do not infer a lower bound on the function class
of an integrated coefficient.

## Affine data

Use the notation of [the four-length calculation](four_lengths.md#the-two-affine-square-roots),
now calling the fourth and fifth lengths $x,y$ respectively.
Fix another length to one. Subscripts zero and one are intercept
and slope in $x$. Use
$$
 A=A_1(x+a),\quad C=C_1(x+c),\quad
 B_i=B_{i1}(x+b_i),\quad D_j=D_{j1}(x+d_j)=\sum_{i\ne j}B_i .
$$
All intercepts and slopes are affine in $y$. They are positive
for positive lengths for our choices, as follows from the
tree and forest formulas and the nonzero tests below. For the
forest assertion, in the network left after deleting vertex zero,
$D_j/A$ is the resistance between the other two terminals.
The two-tree formula for this resistance follows by adding an edge
of variable conductance between them and taking the linear coefficient
in the tree determinant. Thus $D_j$ is the sum over spanning two-forests
separating that pair, with weight the product of omitted lengths.
The half-sum defining $B_i$ keeps exactly the forests isolating
terminal $i$ from the other two. Its coefficients are nonnegative.

The following table uses zero-based edge numbers. The first three
edges are always $0,1,2$.

| Core | 49 | 52 | 53 | 54 | 57 | 65 |
|---|---:|---:|---:|---:|---:|---:|
| $x$ | 3 | 7 | 7 | 7 | 8 | 13 |
| $y$ | 14 | 14 | 13 | 11 | 11 | 14 |

We work off the zero sets of finitely many nonzero polynomials.
In particular the roots of the eight pencils are distinct for
generic lengths whenever used below. For each fixed choice of
the other lengths outside a null set, split the $y$ path at the
finitely many exceptional values. The cotree tests in the
[replay](adjacent.py) certify the nonidentities by specialization.

## Isolating just three moving moments

After the incident lengths the differential in $x$ is
$$
 \left(\frac{R_0}{\sqrt C}+\sum_i\frac{R_i}{\sqrt A}\alpha_i\right)dx,
 \qquad \alpha_i=\arctan\frac{B_i}{\sqrt{AC}}.
$$
Here $R_0$ is rational with poles only among the eight pencils.
Each $R_i$ is rational with poles **only at $A,B_i$**, by the
[explicit face coefficient](tripod.md#four-functions-for-all-moments)
and polynomial translation. For a fixed $i$ write $b=b_i$.
There is a rational function $r$ with the same allowed poles and
a coefficient $k$ rational in the remaining variables such that
$$
 \frac{R_i}{\sqrt A}=\partial_x(\sqrt A\,r)+\frac{k}{\sqrt A(x+b)}.
$$
Indeed $A r_x+A_1r/2$ acts on $(x+a)^n$ by the nonzero multiplier
$A_1(n+1/2)$ for every integer $n$. At $-b$ it removes every
order $m\ge2$ by starting with $(x+b)^{1-m}$, whose leading
multiplier is $(1-m)A(-b)$.

Integrate the derivative by parts. The new integral has the
same type as $R_0/\sqrt C$, since
$$
 \sqrt A\,\partial_x\alpha_i
 =\frac{AC B_{i1}-B_i(C A_1+A C_1)/2}{\sqrt C\,D_jD_k}
 \qquad(\{i,j,k\}=\{1,2,3\}).
$$
The boundary contribution at zero is $-\sqrt{A_0}\,r(0)\alpha_i(0)$.
At infinity use the common upper endpoint and retain the constant
term. The product $\sqrt A\,r\alpha_i$ has only half-integral powers
with no constant since the angle is analytic in $1/x$ near zero
in that variable. Absolute integrability of the sum follows by
Fubini from the [original estimate](tripod.md#determinant-degree-and-convergence),
so divergent powers in the primitives cancel.

The only remaining angle integrals are multiples $k/p$ of
$$
 K_i=\int_0^\infty h\alpha_i\,dx,\qquad
 P=A(-b),\qquad p^2=P,\qquad h=\frac p{\sqrt A(x+b)} .
$$
Choose a continuous square root on each open piece. These integrals
converge individually. At a regular base point use the
[four-length rule](four_lengths.md#definite-evaluation-without-endpoint-regulators)
for their initial values, of weight at most two.

## Differentiating while fixing the two roots

Use primes for $y$ derivatives and put
$$
 \lambda=\frac{a'-b'}{a-b},\qquad
 F=(x+a)\lambda-a',\qquad W=\partial_y+F\partial_x .
$$
Then $W(x+a)=\lambda(x+a)$ and $W(x+b)=\lambda(x+b)$.
Since $2p'/p=A_1'/A_1+\lambda$, the identity
$\partial_y h+\partial_x(Fh)=0$ holds exactly. Hence
$$
 K_i'=F(0)h(0)\alpha_i(0)+\int_0^\infty
 \frac{p B_{i1}}{\sqrt C\,D_jD_k}
 \left[C\left(\frac{B_{i1}'}{B_{i1}}+\frac\lambda2
                  -\frac{A_1'}{2A_1}\right)-\frac{WC}{2}\right]dx .
 \tag{1}
$$
Indeed $hW\alpha_i$ gives the displayed integrand by
$AC+B_i^2=D_jD_k$. The factor $B_i$ from differentiating the
angle cancels $x+b$. At infinity $Fh$ tends to zero. Differentiation
is justified locally uniformly by boundedness near zero and a bound
by a constant times $x^{-3/2}$ at infinity on each compact regular
parameter interval. In (1) the bracket is affine, leaving only
**two simple fractions** after removing $p/\sqrt C$.

## The alphabet and the genus bound

For a pencil with root $-d$ let $q^2=C(-d)$, $z^2=C_0$ with $z>0$.
Then
$$
 \int_0^\infty\frac{dx}{\sqrt C(x+d)}
 =\frac{1}{q}\log\frac{z+q}{z-q}.
 \tag{2}
$$
Use the branch continuous from $q=0$ along the real or imaginary
segment, giving $2/z$ at zero. This follows from $s=\sqrt C$.
For higher powers differentiate in $d$ keeping $C$ fixed.
Polynomial terms times $1/\sqrt C$ integrate in $s$ by powers,
with zero constant term at infinity. This treats every rational
remainder. After differentiation the coefficients are rational
multiples of $1/q$ on the logarithm and rational multiples of $z$
on the algebraic terms, with the limiting case $q=0$ obtained by
the power series. The terms with the logarithm use only $q,z$.

For any root of an affine pencil here, both $A(-b)$ and $C(-d)$
are ratios of a polynomial of degree at most two in $y$ to one of
degree at most one. Thus each square root has at most three
finite branch points. For (1) there is a much stronger fact.
At the root $-d_j$ the identity
$AC+B_i^2=D_jD_k$ gives $q^2=-B_i(-d_j)^2/A(-d_j)$.
In the residual network the effective resistance $D_j/A$ is
the energy of a unit pair after minimizing the cycle currents.
Writing the cycle metric in the form $M_0+x\,vv^{\mathsf T}$ at
$x=0$, the minimized energy is its initial value plus
$x I^2/(1+x v^{\mathsf T}M_0^{-1}v)$, where $I$ is the initial
edge current. This follows by completing the square on the cycle
space. The metric at zero is nonsingular by $A_0>0$. Consequently
$$
 A_0D_{j1}-A_1D_{j0}=(A_0 I)^2,\qquad
 A(-d_j)=\frac{(A_0 I)^2}{D_{j1}}.
$$
The current $I$ is rational. Thus over complex constants the square
class of $q^2$ for (1) is just that of the affine $D_{j1}$.

Write $w=\sqrt{A_0}$. Separate (1) into its boundary and its
two partial fractions. For each resulting iterated integral, the
successive differentials, omitting rational factors and $dy$, are
subsequences starting at the left of the following lists.

| Source | First | Second | Third |
|---|---|---|---|
| Boundary of (1) | $1/p$ | $p/w$ | $1/(wz)$ |
| Either fraction in (1) | $1/p$ | $p/q$ | $1/(qz)$ |

Indeed differentiating $\alpha_i(0)$ gives a rational multiple of
$1/(wz)$, and differentiating the logarithm in (2) gives a rational
multiple of $1/(qz)$. Initial values are taken at the same base point.
Direct boundary terms use just $w,z$. In the direct rational
remainders $q$ can have three finite branch points, but it occurs
only with $z$ and never with $p$.

Every listed differential therefore uses just a square root with
at most four finite branch points and at most four in total, since
the number including infinity is even. For the entire word take
the field generated by $p,w,z$ or $p,q,z$ as appropriate. There
are at most five finite branch points and possibly infinity.
The cover has degree $m\le8$, and the ramification index at each
branch point is two, since locally all units have square roots.
For $s$ branch points the genus of the smooth complete curve is
$1+m(s-4)/4\le5$ by Riemann–Hurwitz. This proves both bounds.

Use the [endpoint prescription](five_lengths.md#the-outer-integration-as-curve-values)
on each piece, replacing the local coordinate there by its square
root at a ramification point. The shorter primitives here are
logarithms, angles and $K_i$. Their derivatives after (1) are
meromorphic differentials times logarithms or angles, allowing
higher poles. At **each** integration step integrate the finitely
many singular powers times log powers explicitly before integrating
the convergent tail. Laurent expansions with finitely many negative
powers and polynomial log coefficients are preserved by this
operation, by termwise integration of a convergent series on a
smaller punctured disk along the chosen ray. Take the constant
terms of the outer primitives. Absolute integrability of their
combined derivative forces cancellation of all divergent terms
on each side of each endpoint. Thus the value is independent of
the intermediate square-root choices and uses ordinary convergent
integrals after the indicated subtractions.

[Exact checks](adjacent.json) include the pair and star forest
polynomials, the transport identity and the branch counts.

~~~sh
python3 -B adjacent.py | cmp - adjacent.json
~~~
