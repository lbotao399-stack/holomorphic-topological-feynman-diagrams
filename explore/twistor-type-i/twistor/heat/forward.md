# Forward solution from the local sphere and disk vertices

Use the [compactification metric and both ordered lines](README.md).
There is a sector in which the initial data can be specified at
**zero heat length**. It includes arbitrary numbers of moving
scalar labels. No extension of a singular product along a diagonal
is needed. The large-length interaction in this construction is
determined by the local data and in general has higher vertices.

## The two leading orders

Introduce a formal counting parameter $\tau$. In the logarithm of the
interaction give the leading sphere weight $\tau^{-2}$ and both the
leading gauge cubic and the leading disk weight $\tau^{-1}$.
Give an open contraction weight $\tau$ and a closed contraction
weight $\tau^2$. This is a grading by topology, separate from
$\lambda$ and the unweighted loop count. Keep the scalar uncontracted.
Write $S$ for the sphere and $B$ for the sum of the other two
interactions, **without** these weights. The precise three polarized
tensors are the [intrinsic leading formulas](../auxiliary/generating.md#inventory-and-intrinsic-leading-vertices)
with $G=(1-\lambda F^2\phi)^{-1}$. The scalar is a smooth section
of $K$ with its Dolbeault factors and $F=Z_0Z_1$. The scalar
differential replaces it by $\partial\eta$, where $\eta$ is the
regular closed two-form. Use the binomial coefficients of $G$
and $\sqrt G$ before polarizing. Work coefficientwise at each
finite arity.

For length $L$ and either species let $\{\, ,\,\}_{L}$ denote the
cross contraction by $K_L$, with superscript $o$ or $c$ indicating
the species. Thus the bracket on even interactions is the
polarization of the operation of making one pair, using
the graded slot signs of the [heat prescription](README.md#both-edges-and-their-homotopy).
At $L=0$ use the identity heat operator on smooth sources.
With $Q$ the free differential including the scalar part, the
equations of degrees $-2,-1$ are
$$
\begin{aligned}
 QS_L+\tfrac12\{S_L,S_L\}^c_L &=0,\\
 QB_L+\tfrac12\{B_L,B_L\}^o_L+\{S_L,B_L\}^c_L &=0.              \tag{1}
\end{aligned}
$$

**Theorem.** Take the connected trees on $S,B$ with the two
lines $P_{0,L}$ of the heat prescription. Sum the terms of
degree $-2$ for $S_L$ and $-1$ for $B_L$, with the ordinary
exponential symmetry factors. These are well-defined continuous
multilinear forms on smooth extendable fields, satisfy (1) for
$0\le L\le\infty$, and tend to $S,B$ at zero. Transport from $a$
to $b$ by the same two tree rules using $P_{a,b}$ gives exactly
$S_b,B_b$ from $S_a,B_a$. At fixed arity this law and the initial
values determine the solution.

## Proof

**Initial identity.** The polarized local formulas extend
holomorphically over the compactification. In a regular frame
the powers of the two defining linear factors in the three vertices
are those of $F,F^2,F^2$, with additional $F^2$ per scalar.
The terms from differentiating the common multiplier on the
two gauge entries cancel by alternation. On the complement of
the divisors choose local holomorphic coordinates making $\Omega$
ordinary volume. For instance on the first chart one may use
$(-1/z,x,y)$. In these coordinates the fields $FX$, the vector
defined by $\iota_V\Omega=\eta$, and the scalar $F^2\phi$
have the original constant-volume kinetic pairing and differential.
Indeed the open Serre pairing is unchanged, the closed edge
at zero is the exterior derivative on a one-form times $\rho$,
and $\partial\eta=(\operatorname{div}_\Omega V)\Omega$.
The [flat moving-scalar identities](../../../physics/anomalies/ks-exchange/minimal.md#explicit-leading-interactions-for-every-scalar-multiplicity)
therefore give (1) at zero. Explicitly the first identity uses
$b'=\rho b^2$ for the sphere weight $b=G/\rho$, with derivative in
$\lambda F^2\phi$. The second uses Jacobi, $f'=fg$, $2f'g=fg'$,
$g'=2g^2$ and $\rho b=2g$ with $f=\sqrt G,g=G/2$.
These are identities for arbitrary jets, after moving derivatives
off one test slot. In regular frames those Euler derivatives are
smooth across the divisors, hence vanish there by density.
Varying the test slot and polarizing proves the integrated identities
on the whole space. No boundary functional can be added by this
extension.

**The connected degree count.** Write $v_s,v_b,e_c,e_o$ for the
two vertex counts and the closed and open edge counts. For a
connected graph with loop number $\ell$ the degree is
$$
      e_o+2e_c-2v_s-v_b=\ell-1+e_c-v_s .
$$
With a $B$ vertex present, contracting all such vertices to one
point still leaves a connected graph on $v_s+1$ vertices with
only closed edges between distinct vertices. Thus $e_c\ge v_s$.
Without a $B$ vertex the degree is $2\ell-2$.
It follows that negative degrees are attained only by the stated
trees. The degree $-2$ interaction has no gauge slot.
A tree at $-1$ has all its $B$ vertices connected by the open
edges. With at least two gauge flags per such vertex at least two
remain external. In particular two disks joined along a closed
line have degree zero and are outside (1).

**Analytic meaning at zero.** On a compact bundle $H_t$ is strongly
continuous at zero in every smooth seminorm, by applying its
spectral expansion to smooth data in the Sobolev norms defined
by powers of $1+\Delta$. The map $h$ loses at most one derivative
and $\partial h$ at most two. Thus $P_{0,L}$ exists on smooth
sources as the integral in these norms, uniformly bounded on
bounded length intervals with this derivative loss. For $L$ near
zero each application costs at most a constant times $L$ in a
fixed seminorm with the corresponding higher input seminorm.
At infinity use the spectral gap and the annihilation of the
harmonic part as in the heat construction.

Root a tree at any external slot. Each leaf vertex with its
other slots filled is a smooth source, by integration by parts
on the compactification. Apply its outgoing line and continue.
All operations at a vertex take finitely many derivatives and
products. This proves smoothness at the remaining slot,
continuity, and convergence as any individual line interval
shrinks. The definition is independent of the root, first by
cyclicity on strictly positive intervals and then by the limit.
It applies also with one heat pair in place of a propagator.
There are finitely many trees in each arity since each local
vertex has at least three inputs.

**Transport.** At positive lengths the constant pair operators
$\mathcal P_{a,b}$ and $\mathcal D_L$ use respectively $P_{a,b}$
and $K_L$ with the above edge weights. Their identity is
$$
      (Q+\mathcal D_b)e^{\mathcal P_{a,b}}
           =e^{\mathcal P_{a,b}}(Q+\mathcal D_a)
$$
by the [kernel calculation](README.md#both-edges-and-their-homotopy).
Apply it to the interaction exponential and divide by the
transported exponential. In the logarithmic equation the surviving
graphs on the right are connected to one distinguished insertion
of the input master defect. This follows by cancelling all components
disjoint from that insertion against the denominator.
The negative input degrees are exactly (1) with $K_a$ at the
joining pair. No same-vertex contraction has negative degree.
A distinguished insertion of degree at least zero cannot contribute
at negative degree. Indeed merging a sphere vertex into its component
needs a closed edge, paying two units, and merging any other vertex
pays at least one. Use a spanning tree oriented away from the
insertion and count all remaining edges with positive weights.

Start with $S,B$ at length $a>0$ and let $a$ decrease to zero.
Each needed defect insertion at negative degree is a tree with
a single $K_a$ edge or a free differential. By the rooted limit
it converges with all its outgoing derivatives to the zero
functional proved in the initial identity. Consequently the
transported negative coefficients satisfy (1). This argument
takes the limit only on trees. Finally the factorization of each
pair exponential at an intermediate length gives composition.
The same degree argument drops all nonnegative intermediate
coefficients. Equivalently, assign each tree edge to one of the
two consecutive intervals and shrink each connected component
of first-interval edges to a vertex. At zero use the same
continuity. Uniqueness follows by transport from zero.

This fixes the actual zero-length vertices in the two negative
degrees. It does not fix degree zero, which includes the closed
exchange between two disks and the open one-loop graphs. The
flat contact cancellation there does not by itself establish the
curved short-time identity.

## Nonzero tree amplitudes with scalar labels at both ends

Use the [open and closed modes](modes.md), $\sigma=\sum_i|Z_i|^2$
and their ordered source convention. Put $s$ labelled scalars on
the tail and $t$ on the head, with $s,t\ge0$. Choose the respective
sections of $K=\mathcal O(-4)$ to be
$$
       \phi_0=\bar Z_3^4/\sigma^4,\qquad
       \phi_1=\bar F^2/\sigma^4 .
$$
Write $R=F^2\phi_0$, $W=F^2\phi_1$. These are nonconstant
smooth functions and $W=(|Z_0 Z_1|^2/\sigma^2)^2$.
For both examples let $b$ be the original spectral index below,
$c=b+4s$, and use the forward interval $[0,L]$.
For a four-tuple of exponents $k$ use the simplex moment
$$
           M(k)=\pi^3\frac{\prod_i k_i!}{(3+\sum_i k_i)!}.
$$
The following values are ordered vertex contractions, with all
scalar polarizations at the indicated vertices, before summing
over different placements.

**Gauge cubic to gauge cubic.** Use the [open test](modes.md#open-edge)
at $m\ge0$, $b=2m+4$, changing the last test $J^\vee$ to
$(R^s J)^\vee$. The result is
$$
  2\lambda^{s+t-1}(1/2)_s(1/2)_t
     \frac{b}{c}\big(1-e^{-2c(c+1)L}\big)
       M(2+2s+2t,3m+2+2s+2t,0,3m+6+4s).                       \tag{2}
$$
Here $(x)_s$ is the rising factorial including the empty product.
Indeed the tail source after stripping the scalar coefficient is
$R^s\bar D f_0$. On the chart, $R=z^2(\bar y/\sigma)^4$.
The antiholomorphic dependence in $f_0$ is exactly
$(\bar y/\sigma)^b$. Consequently
$$
 R^s\bar D f_0=\frac bc\,\bar D(R^s f_0).
$$
The new mode has index $c$ and holomorphic power $2m+1+2s$,
within the range of (2) of the mode calculation. At the other
end the remaining norm is $W^t|R^sJ|^2$. Multiplication by
$|R|^{2s}W^t$ shifts the simplex exponents by
$(2s+2t,2s+2t,0,4s)$ as displayed. The color trace is two.

**Disk to sphere.** Use the same tail as the [closed test](modes.md#closed-edge),
with $b=2m+6$. Use the two one-forms $\beta,\gamma$ there, and put
$$
              \beta_s=R^s\beta,\qquad
              \chi_s=(\gamma\wedge\partial\beta_s)^\vee.
$$
At the sphere use a finite sum of ordered regular two-form
pairs giving head covector $\chi_s\gamma$ before the common
sphere weight $\lambda/\rho$ and scalar factors. Such a test
exists globally on the unrestricted complex. In a volume frame
$dw$, a pair $\iota_u dw,\iota_v dw$ gives the section
$(\iota_v\iota_u dw)\otimes dw$ of $\Omega^1\otimes K$
before multiplication by $F^2$. This alternation identifies
$\bigwedge^2\Omega^2$ with $\Omega^1\otimes K$. Take the preimage
of $\chi_s\gamma/F^2$. It is smooth since
$\gamma=F^2(C_0\partial C_2-C_2\partial C_0)/2$.
A finite partition of unity in bundle frames gives a finite
sum of pairs. Put the antiholomorphic factors on the first
slot, with a cutoff equal to one on its support on the second.
This specifies the test on the full tensor product, independently
of its decomposition. The incoming propagated vector occupies the
third slot of the alternating determinant.

The resulting contraction is
$$
 -\lambda^{s+t+1}s!t!\,\frac{bc}{8}
      \big(1-e^{-2c(c+2)L}\big)
       M(5+2s+2t,2b-8+2s+2t,0,2b+1+4s).                      \tag{3}
$$
In fact $R^s\bar D\beta=(b/c)\bar D\beta_s$, with the index $c$
and power $b-4+2s$. The closed edge differentiates $\beta_s$.
In the wedge with $\gamma$ only the $y$ derivative contributes,
so $\gamma\wedge\partial\beta_s=(c/b)R^s\gamma\wedge\partial\beta$.
Its squared norm has coefficient $c^2/16$ and the indicated
shifts. The single tail color trace is $-2$. The $\rho$ from the
edge cancels the inverse $\rho$ of the sphere. This gives (3),
including the sign. In contrast to sewing two disks, this
contraction contributes already at degree $-1$ in (1).

For example at $m=s=t=0$ the respective values are
$\pi^3(1-e^{-40 L})/(1081080\lambda)$ and
$-\pi^3\lambda(1-e^{-96 L})/192203088000$.
Both vanish at zero and have nonzero infinite-length limits.

### Reproducible finite checks

The [calculation](forward.py) checks the differentiated mode and
the ordered wedge in symbolic coordinates, reconstructs the
scalar Taylor coefficients from $f^2=G$, and computes the norm
integral by three radial beta integrations on the affine chart.
It compares both amplitudes at every $0\le m,s,t\le8$ with the
homogeneous simplex moments. The [record](forward.json) gives
the decay rate, $\lambda$ exponent and coefficient after removing
$\pi^3$. The count check uses the connected components of the
open subgraph on the $B$ vertices, including isolated ones.
If there are $b$ such components and the open graph and the
remaining contracted graph have loop numbers $i,j$, the degree
is $b-2+i+2j$. The three counts group negative two, negative
one and nonnegative degrees respectively over the finite test
ranges. These are arithmetic checks of the formula on count
tuples, without any graph multiplicity.

~~~sh
python3 -B forward.py | cmp - forward.json
~~~

## One positive-length solution with both initial values

There is a way to combine the two transport directions **in one
solution**. Use the grading above throughout. At infinite heat time
prescribe
$$
             J_\infty=\tau^{-2}S_\infty+\tau^{-1}B_\infty .
$$
Here the right hand side uses the limits just proved, including
their higher-arity terms. Choose zero nonnegative degrees at
infinity for definiteness. This choice is additional boundary
data. Then for $L>0$ define the logarithm of the interaction by
$$
      \exp J_L=\exp(-\mathcal P_{L,\infty})\exp J_\infty .
$$
Use the connected expansion to take this logarithm. It obeys
$$
 (Q+\mathcal D_L)\exp J_L=0,\qquad
 \exp J_b=\exp(\mathcal P_{a,b})\exp J_a\qquad (0<a<b).
$$
Moreover its entire negative part is precisely
$\tau^{-2}S_L+\tau^{-1}B_L$, hence has the stated local initial
values at zero.

To justify this boundary condition, (1) at infinity gives
$QS_\infty=QB_\infty=0$ since both heat edges vanish there.
The constant-contraction identity proves the equations just
as in the [large-length construction](README.md#a-finite-scale-solution-and-what-it-fixes).
The vertices here can be distributions. Each one is a continuous
multilinear form on smooth fields by the rooted proof. Its
distribution kernel on the product of the flag spaces acts on
smooth tests. Equivalently, in finitely many coordinate boxes
use a cutoff and Fourier series, where the values on tensor
modes grow at most polynomially in the frequencies by continuity
and the smooth joint test has rapidly decreasing coefficients.
Take the exterior tensor product over vertices. Every contraction
uses a smooth kernel on two distinct flags, even for a loop at a
single vertex. Thus the contractions are well-defined without
multiplying distributions on a common flag. The degree count
still applies to these vertices, which have arity at least three
and no gauge slots in the sphere case. In a connected contribution
of external arity $k$ and loop number $\ell$ there are at most
$k+2\ell-2$ vertices. At any fixed degree the loop number is
bounded by the preceding count. This proves formal finiteness,
including for connected vacuum terms.

Finally transport the genuine initial pair from $L$ to infinity
and back. The pair exponentials are inverse and the nonnegative
intermediate terms cannot affect a negative degree by the same
spanning-tree argument. This proves the asserted matching.
The boundary condition here generally differs from assigning
local cubics alone at infinity. No locality at zero is claimed
in any nonnegative degree.
