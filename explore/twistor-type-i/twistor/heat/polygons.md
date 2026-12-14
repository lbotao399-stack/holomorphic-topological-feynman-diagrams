# A nonzero global one-loop coefficient at every even arity

Use the [positive-length kernels](README.md) and their
[character expansion](spectrum.md). Take the regular degree-one
gauge input
$$
 a\,\bar D X,\qquad
 a=E_{12}-E_{21}\in\mathfrak{so}(8),\qquad
 X=\frac{\bar Z_0\bar Z_1}{(\sum|Z_i|^2)^2}.
$$
The physical input is $a\,\bar D f$ where
$f=F X=p_0p_1$ and $p_i=|Z_i|^2/\sum|Z_j|^2$.
This is a smooth exact Dolbeault input. The calculation is on
cochains and makes no claim of nonvanishing on cohomology.

Let $0<A<B\le\infty$ denote the endpoints, $D=1-e^{-8(B-A)}$,
and suppress the colour and string factors in the open propagator,
writing $P=h\int_A^B H_t\,dt$.
On regular open Dolbeault forms write $M$ for exterior multiplication
on the left by $\bar D f$, and $\operatorname{Str}$ for trace in even
Dolbeault degrees minus trace in odd degrees. Consider the ordered
loop at arity $n=2k\ge2$,
$$
 W_n=\operatorname{Tr}_{\rm ad}((\operatorname{ad}a)^n)
                         \operatorname{Str}((MP)^n).                      \tag{1}
$$
The colour factor is $12(-1)^k$. Indeed the adjoint action has
six two-dimensional rotation blocks on pairs of indices
$1j,2j$ for $3\le j\le8$ and vanishes on all remaining directions.
For every $A\ge16+n$ we have the strict two-sided bound
$$
 \boxed{\displaystyle
 \left|\frac{W_n}{24(-1)^k(D e^{-8A}/30)^n}-1\right|
 <\frac1{100}.}                                                         \tag{2}
$$
The exact value at any positive endpoints is given by the
convergent sum below. In particular for $A=20$, $B=\infty$,
$$
 \left| W_2+\frac{2e^{-320}}{75}\right|
      <\frac{2e^{-320}}{75\cdot 2^{18}} .
$$

## Ordered channel and action coefficient

Take the scalar-free cubic data of the [large-length solution](README.md#a-finite-scale-solution-and-what-it-fixes),
using the interaction $\lambda^{-1}\int F\,\kappa(X,[X,X])/6$
for the leading gauge vertex before polarization. In a connected
one-loop diagram on $n$ external gauge inputs there are $n$
vertices and $n$ internal lines. If there are $d$ disks and
$s$ spheres the number of closed lines is $(d+3s)/2$. The
string exponent is therefore $(d+s)/2$ plus the total vertex
orders above leading. Thus the order $\lambda^0$ uses only leading
gauge cubics. Any attached tree has a terminal cubic receiving
two external inputs of the same colour and vanishes. The surviving
graph is the polygon, allowing a double edge at $n=2$.

In (1) the trace starts just after multiplication on the
ordinary, unshifted Dolbeault space. The coefficient of
$\hbar$ and of the $n$th power of a scalar parameter multiplying
the given external field in the connected interaction is
$W_n/(2n)$ at $B=\infty$, with the vertex-counting parameter set
to one. To check the conventions, retain the quadratic term in the
fluctuation $Y$ at each vertex. It is
$\int\kappa(Y,[a\,\bar D f,Y])/(2\lambda)$.
A single cycle of Wick pairs of these quadratic terms gives
$1/(2n)$ times the supertrace of the product of the covariance
and the Hessian on the **shifted** coefficients. Indeed the $n!$
vertex divisor and $2^n$ choices at the quadratic slots leave
only the $2n$ cyclic and reversal symmetries. At $n=2$ the two
pairings give $2/(2!\,2^2)=1/4$. In a homogeneous basis the
product preserves Dolbeault degree. Closing the chain moves
one graded index past its dual, giving the trace sign of that
shifted degree.

Under the Serre pairing the two maps along a chain are the
propagator and $M$ times $\operatorname{ad}a$. More explicitly
the pairing takes degrees summing to three, and both the
covariance and Hessian in component form take indices summing
to two. Raising and lowering the intervening slot gives $PM$ on
each fixed degree, with a possible Koszul sign depending only
on that degree. It repeats at each vertex and cancels for even
$n$, as does the backward propagator sign. The two string factors
cancel. Finally the shift of coefficients negates the supertrace
and moving the odd $P$ around the other $2n-1$ odd operators
negates it again, giving exactly (1). This calculation uses
positive lengths throughout. It is separate from the forward
construction in negative topology degrees.

## Exact value by finite matrices

Let $J_\nu$ denote the isotypical kernel and $\lambda_\nu$ the
eigenvalue in the [spectrum formula](spectrum.md#exact-summands).
The scalar evaluation before the graph divisor is
$$
 W_n=12(-1)^k
 \sum_{\nu_1,\ldots,\nu_n}
 \operatorname{Str}\!\left(\prod_{j=1}^n M h J_{\nu_j}\right)
 \prod_{j=1}^n\frac{e^{-\lambda_{\nu_j}A}-e^{-\lambda_{\nu_j}B}}
                       {\lambda_{\nu_j}} .                              \tag{3}
$$
The supertrace is now finite rank, evaluated by the matrix
integrals in (3) of the spectrum formula with the specified
multiplication at each vertex. Fixing one label makes all other
choices finite by the tree rule there. Alternatively collect in
the two exponent sums after expanding the endpoints. There are
only finitely many labels contributing at any fixed sum of the
exponents. The series is absolutely convergent, including at
$B=\infty$. All its scalar coefficients are rational.
Indeed the relevant matrix integrals may use integral matrix
units in the defining and dual spaces, and the polynomials for
$f$ and its antiholomorphic frame derivatives have rational
coefficients. Invariant tensors for Haar integration are found
by the complexified matrix-unit equations over the rationals,
with the ordinary tensor metric in these bases.

## First spectral term

The centre condition is $a+2b+3c=2\bmod4$ on the three diagram
labels. The lowest eigenvalue is 8 on the representation
$V=\Lambda^2\mathbb C^4$, labels $(0,1,0)$. Every other eigenvalue
is at least 12 by the Casimir formula. For instance for
$a+b+c\ge3$ the linear part alone is at least nine before
the shift by three. The other cases are immediate by the centre
condition.

At a line $L\subset\mathbb C^4$ the two pieces of $V$ are
$L\wedge L^\perp$ and $\Lambda^2 L^\perp$. On restriction to
$K$ these are exactly the open fibres of Dolbeault degrees one
and two. They are irreducible and distinct, and the degree-zero
and degree-three fibres are absent. Hence $V$ occurs once at
each of those two degrees and nowhere else. The differential
$D_0=\bar D$ is an isomorphism between the two copies by the
positive eigenvalue and the absence of adjacent degrees.
On this subspace $P$ is $D e^{-8A}D_0^{-1}$ from degree two
to degree one and vanishes on degree one.

Let $T_j$ be multiplication by $f$ compressed to the copy in
degree $j$. Since $M=[\bar D,f]$, the compression of $M D_0^{-1}$
on degree two is $D_0 T_1 D_0^{-1}-T_2$. We compute both
multiplications exactly. In unitary identifications with $V$,
the evaluation of an eigenfield is the orthogonal component
on the corresponding fibre, up to a scalar by equivariance.
The normalized squared scalar is two when the base measure is
probability, since the fibre ranks are three and $\dim V=6$.
The differential intertwines the identifications up to a scalar
which cancels. Thus with $\Pi_L$ the orthogonal endomorphism
of $V$ onto $L\wedge L^\perp$, the difference is
$$
                 2\,\mathbb E\big[f(2\Pi_L-I)\big].
$$
The matrix is diagonal on $e_i\wedge e_j$ by independent phase
symmetries. The corresponding diagonal of $\Pi_L$ is $p_i+p_j$,
as is seen by contraction with a unit vector of $L$. By the
[simplex law](modes.md#open-edge), $\mathbb E f=1/20$ and
$$
  \mathbb E(f p_i)=\frac{1+\mathbf1_{i\in\{0,1\}}}{120}.
$$
This gives eigenvalues $1/30$ on $01$, $-1/30$ on $23$
and zero on the other four basis vectors. The surviving trace
has degree two, hence positive sign. Compression at every edge
of (3) therefore gives the exact term
$24(-1)^k(D e^{-8A}/30)^n$.

## Remainder and nonvanishing

In the Fubini–Study metric
$|\bar D f|^2=p_0p_1(p_0+p_1-4p_0p_1)\le1$ by differentiating
in affine coordinates. Thus $\|M\|\le1$. On a $\lambda_\nu$
eigenspace $\|h\|\le\sqrt{2\lambda_\nu}$ by the Laplacian identity,
and for $\lambda_\nu\ge8$,
$$
 \|P J_\nu\|\le
 \frac12\sqrt{\lambda_\nu/8}\, D e^{-\lambda_\nu A},
$$
using $(1-e^{-\lambda_\nu t})/(1-e^{-8t})\le\lambda_\nu/8$.
Consequently $\|P\|\le D e^{-8A}/2$ for $A\ge1$. Remove the
lowest isotype, calling the remaining operator $P_>$. The rank
per label is at most $8d_\nu^2$ by matrix coefficients and the
total fibre rank. With $p$ the diagram size,
$\lambda_\nu\ge \max(12,p+3)$ on the rest. Since
$\sqrt{\lambda_\nu/8}\le2e^{\lambda_\nu-12}$ there,
$$
 \|P_>\|_1
 \le 8D e^{-12A}\sum_{p\ge0}(p+1)^{14}
               e^{-(A-1)\max(0,p-9)}
 <8\cdot10^{15}D e^{-12A} \qquad(A\ge18).                               \tag{4}
$$
Here $\|\ \|_1$ is the trace norm. Through $p=9$ use the
finite sum directly. Thereafter the ratio is below $1/2$
even replacing $e$ by 2, so the omitted sum is below $10^{14}$.

Telescoping the $n$ factors and using trace norm on the one
difference bounds the absolute error in (1) by
$12 n\|P_>\|_1(D e^{-8A}/2)^{n-1}$. Dividing by the first term
gives the upper bound
$8\cdot10^{15}n\,15^n e^{-4A}$. For $A\ge16+n$ this is below
$8\cdot10^{15}\cdot16/2^{64}<1/100$, using
$n(15/16)^n<16$. The stated bubble interval follows by putting
$n=2,A=20$ in the same bound and using $e>2$.

## Replay

The [matrix check](spectrum.py) verifies the entire exterior
Casimir reduction, small spectral labels, lowest-mode restrictions,
the trace signs by degree, all six diagonal moments, the colour
rotation powers and both rational remainders. [Receipt](spectrum.json).

~~~sh
python3 -B spectrum.py | cmp - spectrum.json
~~~
