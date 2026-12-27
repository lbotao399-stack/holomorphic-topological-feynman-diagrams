# The scalar response at the commutative point

Take either branch of the [regular matrix theory](bulk.md) at $e=0$,
with $K\ge1$ colours and $\epsilon_1=\hbar/(4\pi^2)$. For the
[trace dual of the cubic](colours.md) on two identity colours, write
$x=[p,q]$ for the planar area and suppress the outgoing plane wave.
At **every rank**,
$$
 \boxed{\displaystyle
 [e]\,J(1,1)=\frac{2\sinh(\epsilon_1 x/2)}{\epsilon_1}\,1 .}       \tag{1}
$$
Here $[e]$ extracts the linear coefficient of the odd polynomial
in $e$ at each area degree. The quotient on the right cancels formally.
The identity sector is free at the point itself.
Its first variation receives a nonzero term at every even loop order.

For scalar line modes use the [physical generators](modules.md)
$S_{m,n}=e\,t_{m,n}$, retaining their images in the regular algebra
at $e=0$. The commutator divided by $e$ is taken **before**
specialization. For nonnegative integer powers $m,n$ of the coordinates
$z,w$ the result is
$$
 \boxed{\displaystyle
 \left.\frac{[S_{m,0},S_{0,n}]}e\right|_{e=0}
 =
 \sum_{\substack{r\ge0,\ 2r+1\le\min(m,n)\\\mathrm{loop\ pairs}}}
 \frac{\epsilon_1^{2r}}{4^r}
 (2r+1)!\binom{m}{2r+1}\binom{n}{2r+1}
 S_{m-2r-1,n-2r-1}.}                                            \tag{2}
$$
The right side is the Moyal bracket on the labels of the central
generators. The bracket extends by the Leibniz rule to the central
polynomial factor. Products of these generators are independent
observables. The rule does not identify their products with products
of their polynomial labels.

For equal odd powers the part multiplying $S_{0,0}$ is
$$
\begin{array}{c|c|c}
 m=n&\text{loop order}&[S_{0,0}]\left.([S_{m,0},S_{0,n}]/e)\right|_{e=0}\\\hline
 3&2&3\epsilon_1^2/2\\
 5&4&15\epsilon_1^4/2\\
 7&6&315\epsilon_1^6/4\\
 9&8&2835\epsilon_1^8/2
\end{array}
$$
In particular the first six-loop bulk term is
$e\,\hbar^6 x^7\,1/(322560(4\pi^2)^6)$.
The six-loop count here uses $\hbar$ at fixed $e$ in the five-dimensional
matrix theory. The [planar six-loop test](../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/sixth_contact.md)
instead fixes $\sigma_2=0$ at rank one and extracts three powers
of $\sigma_3^2$.

## Bulk derivation

The [polynomial divisibility](bulk.md#proof) gives one factor of $e$
at every vertex touching a scalar leg. A trivalent invariant meeting
two scalar legs has three scalar legs. Evaluate the four-input master
equation on identity colours at order $e^2$. At most two vertices
can meet scalar flags. A vertex with three exterior flags would be a
whole connected component. Thus the four inputs must be distributed
two on each of two vertices. The remaining flags on both are scalar.
The inverse trace pairs them directly, since a further scalar flag
would cost a third power of $e$. Connectivity leaves just this tree.

Write $F(x)1=[e]J(1,1)$. The three possible pairings of four conserving
waves give, after cancelling $\operatorname{tr}1=K$,
$$
 F(x)F(y-z)+F(y)F(z-x)+F(z)F(x-y)=0 ,
 \qquad (x,y,z)=([01],[12],[20]).
$$
The three areas range freely on a dense open set. Here $z$ denotes
the third area. The first two scalar terms follow from the
[first vertex](coproduct.md#which-scalar-mode-couples-to-the-identity)
and the [weight-four graphs](projection.md) by trace splitting.
$$
 \begin{aligned}
 J_1(1,1)&=e\,1,\\
 J_3(1,1)&=\left[
 \frac e3\left(\frac{e^2}8+\frac{3K^2+10}{80}\epsilon_1^2\right)
 -\frac{eK^2}{80}\epsilon_1^2\right]1
 =\frac{e(e^2+\epsilon_1^2)}{24}1 .
 \end{aligned}
$$
Thus $F$ is odd, $F'(0)=1$ and $F'''(0)=\epsilon_1^2/4$.
Differentiate the three-wave equation in $z$ at zero, then twice
in $y$ at zero. This yields
$$
 F(x-y)=F(x)F'(y)-F(y)F'(x),\qquad
 F''(x)=\frac{\epsilon_1^2}4F(x).
$$
The unique formal solution is (1). The cancellation of the two
$K^2$ terms in $J_3$ fixes the parameter of the entire series.

## Line and fusion

The [ordered two-ghost relation](ordered.md) applies before projecting
onto words. In every surviving positive-cycle graph the two scalar
ghosts meet distinct vertices. If they meet the same vertex, the
currents enter the rest through a single momentum $p+q$. The two
holomorphic current blocks then have dependent rows. Equivalently
the only other possible source is the folded root. A free ghost on
the line leaves a component with at most one exterior momentum and
also gives zero. Two distinct scalar vertices cost $e^2$, and
[regular ordering](regular.md) introduces no negative powers. Thus
only the tree and the free commutator contribute to (2). On arbitrary
exponentials they give (1) with the surviving scalar letter at $p+q$.
Taylor expansion gives (2).

The commutator with any scalar generator vanishes modulo $e$.
Changing a lift by $e$ times an arbitrary word therefore leaves the
divided commutator of two central elements unchanged at $e=0$.
Jacobi and Leibniz descend. The [two-line coproduct](regular.md#meromorphic-coproduct)
is Poisson on these central elements. Their specialization is a sum
of one letter at each position, with a translation in $w$ on the
second line. Translation preserves the Moyal bracket.

On traceless currents, a scalar commutator divided by $e$ gives
a derivation. The [cubic test](outer-action.md) detects the exact
quadratic colour term left by commuting two such derivations.
For two defining lines this term separates symmetric and antisymmetric
colour channels even though (1) and (2) are independent of rank.

## A restriction on deformations of line states

Fix a branch and a module on which every specialized $S_{m,n}$ acts
by a scalar. A lift to a free module over the dual numbers in $e$
requires **all these scalars to vanish**. Indeed, two operators scalar
modulo $e$ commute modulo $e^2$. The exact translation relation is
$$
 [S_{1,0},S_{m,n+1}]=e(n+1)S_{m,n}.
$$
Freeness gives the assertion for every $m,n$, including $m=n=0$.

For a formal flat lift with scalar special fibre this gives a unique
action of all the unscaled $t_{m,n}$ by division by $e$.
Multiplication by $e$ is injective and the unscaled identities hold
after inverting $e$, hence already on the module.
Conversely any such unscaled family restricts to a regular family
with vanishing specialized $S_{m,n}$.

For $K\ge2$, $\epsilon_1\ne0$ and a single finite irreducible
colour type with scalar character, vanishing is also **sufficient**
for existence. For trivial colour the zero action extends. For a
nontrivial type the [isotypic classification](highest.md#list) leaves
the defining or dual oscillator with the nonzero root $\beta$ at
$e=0$. The two types coincide for $K=2$. Continue that root by
$\beta(e)(\beta(e)+K\epsilon_1)=e^2$. Its derivative in the root
variable at zero deformation is $-K\epsilon_1\ne0$.
On the old multiplicity space replace $p$ by
$\beta(e)p/\beta(0)$ and keep $q$ fixed, so $[p,q]=\beta(e)$.
Use the [defining or dual action](oscillators.md) with these
operators and $S_{m,n}=e\,\operatorname{Sym}(p^m q^n)/\beta(e)$.
This gives a formal family with the prescribed reduction.
The criterion concerns algebraic line modules.

## Replay

The [coefficient calculation](scalar_response.py) checks the trace
cancellation symbolically, the full Moyal tree polynomial through
sixteen loops, mixed jets and translation of the two-line bracket.
It also checks the [colour splitting](outer-action.md#two-defining-lines)
and the [translation coefficient](line-response.md). The
[obstruction to changing the action](no-lift.py) has its own replay.
Use Python with SymPy.

~~~sh
python3 -IB scalar_response.py | cmp - scalar_response.log
~~~
