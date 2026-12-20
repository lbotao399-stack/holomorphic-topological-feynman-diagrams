# Colliding defining lines

Use the polynomial specialization of [the line algebra](../regular.md)
and the defining line of [the representation calculation](../modules.md).
Let $N$ count defining lines of colour dimension $K\ge2$ and
let $j\ge2$ count lines brought together in each cluster.
Use the bulk parameters on one of the loci
$$
 \epsilon_1=\frac{\hbar}{4\pi^2}\ne0,\qquad
 \epsilon_2=\sigma j\epsilon_1,\qquad \sigma\in\{1,-1\}.
                                                               \tag{1}
$$
Here $\sigma$ is the exchange character, trivial or sign,
in the polynomial extension specified below. At separated points
we use the defining representation of
[Gaiotto–Rapčák–Zhou (GRZ), (2.21)–(2.23)](https://arxiv.org/abs/2309.16929v3).

For one cluster the quotient at coincidence has colour
$\operatorname{Sym}^j\mathbb C^K$ for $\sigma=1$ and
$\bigwedge^j\mathbb C^K$ for $\sigma=-1$. Its coordinate pair,
with $u$ the common position, is
$$
 p=\frac{\epsilon_2}j\partial_u,\qquad q=u,\qquad
 [p,q]=\sigma\epsilon_1 .
$$
It carries exactly the [all-jet action](../oscillators.md).
For any number of clusters of this same size, with arbitrary
single lines allowed, the action on ordered distinct-centre
germs in potential gauge is the iterated GRZ coproduct of these
smaller representations. Its [global polynomial states](global.md)
satisfy additional collision conditions.

This constructs a quotient of a chosen polynomial extension of
the separated action. It would be zero if one first inverted
all original differences. No positive-norm bound state or
absolute time-ordered integral at coincidence is assumed.

## Polynomial extension and the ideal

Use coordinates $x_i$, $1\le i\le N$, spin space
$(\mathbb C^K)^{\otimes N}$, spin swaps $P_{il}$ and coordinate
swaps $\tau_{il}$. In the crossed product the simultaneous
transposition acts by $\sigma P_{il}\tau_{il}$. The inverse
trace tensor on defining colours is $P_{il}$. In the Dunkl
formula (2.21) make the derivative shift
$$
 \partial_{x_i}\longmapsto
 \partial_{x_i}-\frac1j
     \sum_{\substack{l\ne i\\\mathrm{sites}}}\frac1{x_i-x_l}.
$$
It preserves the differential relations since the subtracted
one-form is closed and permutation-equivariant. On an ordered
chamber it is conjugation on the input by the Vandermonde
to power $-1/j$. The exchange character is specified separately.
The new momentum on all polynomials is
$$
 y_i=\epsilon_2\left(\partial_{x_i}
    -\frac1j\sum_{\substack{l\ne i\\\mathrm{sites}}}
                \frac{1-\tau_{il}}{x_i-x_l}\right).                \tag{2}
$$
The numerator is applied before division. For example the
commutator with $x_l$ for $l\ne i$ is
$\epsilon_2\tau_{il}/j=\epsilon_1(\sigma P_{il}\tau_{il})P_{il}$.
Thus this is the GRZ polynomial action before projecting to
simultaneous invariants. On those invariants the condition is
$F(\tau_{il}x)=\sigma P_{il}F(x)$.

Let $m$ count clusters, $N=mj+n$ with $n\ge0$ singletons.
Use the reduced union $X_{m,j}(N)$ of the permutations of
$$
 x_1=\cdots=x_j,\quad\ldots,\quad
 x_{(m-1)j+1}=\cdots=x_{mj}.
$$
Its vanishing ideal is stable under (2), the type-A restriction of
[Feigin](https://arxiv.org/abs/0809.3487).
Indeed at a generic point of one component a polynomial
vanishing on the union has zero tangential derivatives. A term
swapping across different centres vanishes. For a block $A$
of size $j$ and $i\in A$ the internal part of $y_i/\epsilon_2$
at coincidence is
$$
 \partial_{x_i}
 -\frac1j\sum_{\substack{l\in A,\ l\ne i\\\mathrm{block\ sites}}}
       (\partial_{x_i}-\partial_{x_l})
 =\frac1j\sum_{\substack{l\in A\\\mathrm{block\ sites}}}
       \partial_{x_l}.
$$
This is tangent. On a singleton only the tangential derivative
remains. The coefficient of the normal derivative before
imposing (1) would be $1-\sigma j\epsilon_1/\epsilon_2$.
For the full single-block vanishing ideal, applying the operator
to a linear difference proves necessity in this construction.

Tensor the quotient with spins and take simultaneous invariants.
A block stabilizer imposes exactly the indicated symmetric
or exterior power. With a single block and no spectators
the coordinates all act as $u$ and each $y_i$ acts as
$(\epsilon_2/j)\partial_u$ on the quotient. Formula (2.23)
sums the colour generators and gives the scalar modes with
factor $j/\epsilon_2$. In particular the charge of the
physical identity input is $j e/\epsilon_2$, the sum of the
original charges.

## Separated blocks

Write $n_A$ for the size $1$ or $j$ of block $A$, $u_A$
for its common coordinate and $\partial_A$ for differentiation
in that variable. Put $r_{AB}=u_A-u_B$ and write
$X_A$ for the sum of the actions of a matrix $X$ in the block.
Let $\Omega_{AB}$ be the inverse defining-trace tensor acting
between these two colour representations, equal to the sum of
all $P_{il}$ across the two blocks. This sum commutes with
the internal permutations.

On the signed invariants the polynomial-gauge operator
$t_{2,0}/\epsilon_2$ becomes
$$
\begin{aligned}
 &\sum_{\substack{A\\\mathrm{blocks}}}\frac{\partial_A^2}{n_A}
 -\frac2j\sum_{\substack{A<B\\\mathrm{block\ pairs}}}
      \frac{n_B\partial_A-n_A\partial_B}{r_{AB}}\\
 &\qquad +\frac2j\sum_{\substack{A<B\\\mathrm{block\ pairs}}}
           \frac{n_A n_B-\sigma\Omega_{AB}}{r_{AB}^2}.             \tag{3}
\end{aligned}
$$
This is [Feigin–Vasilev–Vrabec, Proposition 3.7,
(3.10)–(3.11)](https://arxiv.org/abs/2509.14099v2),
with their centre coordinate $\sqrt{n_A}u_A$ and their spin
transposition $\sigma P_{il}$. To check it directly, expand
the squares of (2). The distinct triple terms cancel by the
three partial fractions on a triangle. Before restriction each
pair contributes
$$
 -\frac2j\frac{\partial_{x_i}-\partial_{x_l}}{x_i-x_l}
 +\frac2j\frac{1-\tau_{il}}{(x_i-x_l)^2}.
$$
For an internal pair the limit on a polynomial is
$-(\partial_{x_i}-\partial_{x_l})^2/j$ by Taylor expansion.
These terms turn the block Laplacian into $\partial_A^2/n_A$.
Across blocks, use equivariance and sum.

Let $\phi=\prod_{A<B}r_{AB}^{n_A n_B/j}$ in a local branch,
with the product over block pairs. Pass from polynomial states
$F$ to $\phi^{-1}F$. Conjugating (3) by $\phi^{-1}$ on the
left and $\phi$ on the right cancels the first derivatives.
The mixed contributions from three blocks have the common
factor $n_A n_B n_C/j^2$ multiplying
$$
 \frac1{r_{AB}r_{AC}}+\frac1{r_{BA}r_{BC}}
      +\frac1{r_{CA}r_{CB}}=0 .
$$
For a pair the spin-independent contribution to (3) becomes
$$
 \frac{2n_A n_B-n_A-n_B}{j}
        -\frac{n_A n_B(n_A+n_B)}{j^2}
 =-\frac{2n_A n_B}{j^2}
$$
in front of $r_{AB}^{-2}$, by $n_A,n_B\in\{1,j\}$. Hence
$$
\begin{aligned}
 T_{0,l}(X)&=\sum_{\substack{A\\\mathrm{blocks}}} u_A^l X_A,\\
 t_{2,0}&=\sum_{\substack{A\\\mathrm{blocks}}}
               \frac{\epsilon_2}{n_A}\partial_A^2
 -2\epsilon_1\sum_{\substack{A<B\\\mathrm{block\ pairs}}}
     \frac{\Omega_{AB}+\epsilon_1 n_A n_B/\epsilon_2}{r_{AB}^2}.
                                                                  \tag{4}
\end{aligned}
$$
This is the potential gauge of (3.12) in the same source.
The scalar term in the pole has the indicated sign on **both**
branches. It is the scalar term in
[the two-line calculation](../coproduct.md), since the two
unscaled zero modes are $n_A/\epsilon_2,n_B/\epsilon_2$.
The simple pole from $[t_{2,0},T_{0,1}(X)]/2$ is
$\epsilon_1[X_A,\Omega_{AB}]/r_{AB}$ for each block pair.
The individual part is $(\epsilon_2/n_A)X_A\partial_A$.

## Why this fixes the full action

Translate each block by its centre and expand each rational
kernel in the corresponding GRZ region of (5.4). The primitive
$w$ modes sum as in (4), so iterating (5.4) gives the indicated
double pole exactly once for each pair. This proves agreement
on $T_{0,l}$ and $t_{2,0}$. The identity input gives $t_{0,l}$
by $\epsilon_2\ne0$. The recurrence (A2),
$$
 [t_{2,0},T_{k,l+1}(X)]=2(l+1)T_{k+1,l}(X),
$$
and the same recurrence for the scalars give all jets.
At disjoint block centres one can prescribe arbitrary germs
on the ordered component in its internal invariant colour space
and transport them to the other components. Thus the entire
local action agrees. This step neither claims surjectivity
on global polynomial tensors nor assumes a branch of the
fractional power across a collision.

When $\sigma=-1$ and $j>K$ the block spin vanishes.
At $j=K$ the determinant block has $e=0$, trivial traceless
action and zero physical scalar action. Indeed
$\Omega_{AB}=n_B$ on a determinant block $A$, cancelling
$\epsilon_1 K n_B/\epsilon_2=-n_B$ in (4).
For $j=K-1$ and $j\ge2$ the block is dual defining on traceless
colours with $[p,q]=-\epsilon_1=\epsilon_3$.

[Pair channels](pairs.md) · [Global states](global.md).
