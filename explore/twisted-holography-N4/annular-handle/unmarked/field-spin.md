# A bounded tangent spin cannot carry all the fan contacts

Fix $N\ge2$ and $g\ne0$. Consider any assignment from D3
superfields to fields on the punctured fivefold
$\mathbb C^2\times(\mathbb C^3\setminus0)$. We ask if a
calculation using just these assigned fields can recover $Q_n$
on ordinary products of single gravitons, with the input labels
specified. The question is about the **actual cochains**,
including all tangent Taylor coefficients.

For the usual polyvector and Dolbeault field types, the answer
is negative for **every** $n\ge1$ under the following hypotheses.

1. The assignment is defined on polynomial tangent profiles with
   coefficients in finite exterior algebras, and commutes with
   linear substitutions of the odd constants. It is invariant
   under simultaneous constant color conjugation.
2. It intertwines simultaneous tangent translations and the
   determinant-one rotation
   $(x,y)\mapsto(sx,s^{-1}y)$, $|s|=1$. The two tangent
   coordinates are dual to the physical dotted derivatives.
   The D3 ghost and scalar coefficients have no intrinsic
   tangent indices. The bulk fields transform by tensor pullback.
3. The subsequent calculation has no other D3-dependent data.
   In particular a color derivative taken before passing to
   these fields is outside the hypothesis.

There is no bound on the number of assigned fields, the orders
of input jets in an assignment, or the descendant levels. The
assignment need not be local or linear. Dependence on the odd
constants must make sense as above, as for polynomial identities
in the D3 letters. An operation defined only on equivalence
classes or requiring a restriction of tangent profiles is a
different comparison.

More generally let the fiber weights of the assigned fields
under this rotation be bounded in absolute value by $w$.
The weight of a component is the integer $j$ in its factor
$s^j$. For every $D>w$ there are two configurations with
identical entire assigned fields and different $Q_n$ responses
at total input tangent order $D$. In the fivefold application
$w=2$ suffices. Indeed the two tangent vector generators have
opposite unit weights, as do the two barred tangent differentials.
A subset of either pair has total weight at most one in
absolute value. All normal coordinates and generators and
the ordinary descendant variable have weight zero. This gives
$w=1$ on fields without tangent barred differentials. The
tangent bivector in the flux has weight zero.

For example, in the full field space an order-two response
with three input derivatives differs by
$$
                \frac{21\mathrm i g^2\tau^3}{20(32\pi^2)^2}
                                                               \tag{1}
$$
in a specified exterior coefficient, with $\tau=1/2$. This is
a three-graviton fan test. It is separate from the
[one-handle test on a single word](handle-descent.md#the-one-handle-coefficient-itself).

## The two-color family

We use the [two-color contact](../../../../notes/reviews/2026-12-13-contact-local.md#a-lower-bound-with-only-single-gravitons),
with extra independent constants that permit testing the
assignment without a polynomiality or finite-order hypothesis.
Let $L=n+D$ and take $L$ independent pairs of odd generators
$\alpha_i,\beta_i$. Put
$$
 R(x)=\prod_{i=1}^L(\alpha_i+x\beta_i),\qquad
              A(x)=a R(x),\qquad B(x)=b R(x).
$$
Here $a,b$ are products of disjoint new odd generators, one
each if $L$ is odd and two each if $L$ is even. Thus $A,B$
are even and both have private factors. Define $\Omega$ by
$$
                       A(x)B(t)=(t-x)^L\Omega .
$$
This is a nonzero exterior monomial up to the fixed ordering
sign, since the two occurrences of each affine factor multiply
to $(t-x)\alpha_i\beta_i$.

For the Pauli matrices divided by two, $t_1,t_2,t_3$, in
one block take
$$
 \begin{aligned}
    T&=\begin{cases}t_1&n\text{ odd},\\ t_2&n\text{ even},\end{cases}\\
    \gamma^1&=t_3,\qquad \gamma^2=t_1 B(x),\\
    c&=\xi A(x)T+\eta y^n t_3/n!.
 \end{aligned}                                                  \tag{2}
$$
The two odd constants $\xi,\eta$ are independent of all the
others. All omitted fields vanish. Compare (2) with the
configuration obtained by setting $A=B=0$. Both are traceless.
This construction also applies in the full matrix theory.

## Why all assigned fields agree

First work at tangent point zero. Temporarily replace
$\eta y^n/n!$ by $\sum_{j=0}^n e_j y^j$ with independent odd
generators $e_j$. Evaluate one output coefficient on this
universal test family. It is an element of the exterior algebra,
possibly with distributional coefficients in the normal variables.
The following restrictions come solely from linear substitutions.

* Call the generators of $\xi a$ the first private group and
  those of $b$ the second. Rescaling any two generators of one
  group by reciprocal factors fixes the input. Hence an output
  monomial must contain all or none of each group.
* Negate one generator in each private group. On (2) this
  change is conjugation by $\operatorname{diag}(\mathrm i,-\mathrm i)$
  on the block, extended by identity. It negates $t_1,t_2$
  and fixes $t_3$. Invariance forces both groups to occur
  together or both to be absent.
* For each $i$ scale $\alpha_i,\beta_i$ together by a nonzero
  number, and one generator in each private group by its
  reciprocal. This fixes the input. Thus a monomial containing
  both groups must also contain both members of every pair.
  One containing neither group contains none of those pairs.

The terms without the private groups give the answer with
$A=B=0$, by substitution. Every possible distinguishing term
is therefore a multiple of $\xi\Omega$ times an exterior
monomial in the $e_j$.

Under the tangent rotation the same change of input is obtained
by replacing $\beta_i$ by $s\beta_i$ for every $i$ and $e_j$
by $s^{-j}e_j$. At the origin the monomial $\xi\Omega$ has
weight $L$ and $\xi\Omega e_j$ has weight $L-j\ge D$.
Neither is an allowed output if $D>w$. Terms with two or more
$e_j$ disappear on taking them all proportional to a single
odd constant.

For evaluation at $(u,v)$ use the translated input at zero.
The substitutions are now
$$
       \alpha_i\longmapsto\alpha_i+u\beta_i,\qquad
       e_j\longmapsto\eta\,\frac{v^{\,n-j}}{j!(n-j)!}.
$$
These are linear substitutions of odd generators. The same
argument applies at every point, proving equality as fields.
It also proves equality after all subsequent Taylor derivatives.

This pointwise argument covers distributional fields as well.
After smearing the normal variables, every tangent translate
on the universal family depends polynomially on the translation.
Indeed the affine pairs and the coefficients of the degree-$n$
diagonal ghost undergo finite linear substitutions with polynomial
entries in the displacement. The exterior algebra is finite.
Consequently the tangent distribution itself is polynomial.
One proof is to convolve in tangent directions with a compact
smooth approximate identity. Each resulting function is a
polynomial of uniformly bounded degree by testing the translated
distribution. That finite-dimensional space is closed under
distributional limits. Hence the evaluation at zero used above
is legitimate. This also explains why the result does not
require a choice of regularization in the assignment.

## An unequal contact for every order

At $n=1$ take the ordered pair
$\tfrac12\operatorname{Tr}((\gamma^1)^2)$ and
$\operatorname{Tr}(\beta_1\gamma^2)$.
At $n\ge2$ take
$$
 \operatorname{Tr}(\beta_1\gamma^1-\beta_2\gamma^2),\qquad
 \operatorname{Tr}(\beta_2\gamma^1),\qquad
 \operatorname{Tr}(\beta_3\gamma^2),
 \qquad n-2\text{ copies of }
 \operatorname{Tr}(b'\gamma^1+\beta_3\beta_2),
 \qquad b'=b/(\mathrm i g).
$$
All are length-two single gravitons. Displace only the second
factor of the pair or the third factor of the longer product
by $(t,0)$. Write $O(t)$ for the resulting ordinary product
series and $p$ for the weight of the last path input at the
first fan endpoint, with expectation taken in the normalized
fan measure.

The answer on (2) is
$$
 \begin{aligned}
   Q_n([t^D]O(t))
     &=\frac{g^2\tau^{n+1}\xi\eta\Omega}{(32\pi^2)^n}
       \frac{(n+D)!}{D!\,n!\,(n+1)!}\,
         \mathbb E(1-p)^D\,
       \begin{cases}
             1 & n\text{ odd},\\
             \mathrm i & n\text{ even}.
       \end{cases}
 \end{aligned}                                                  \tag{3}
$$
For clarity, the [common odd-coordinate rule](ordered-character.md#common-odd-coordinates-and-color-order)
requires one hit on each factor. The alternative $\beta_2$
in the first factor at $n\ge2$ conflicts with the required
second $\beta_2$ hit. The displaced factor leaves $t_1 B(t)$
and all others leave $t_3$. In the orientation with the
$y$ ghost second, the displaced factor must supply the
innermost commutator with $t_3$. The trace of the resulting
chain is
$$
          \operatorname{Tr}(T\operatorname{ad}_{t_3}^{n}[t_1,t_3])
              =\begin{cases}
                  -\tau & n\text{ odd},\\
                  -\mathrm i\tau & n\text{ even}.
                \end{cases}
$$
The profile product is
$A^{(n)}(pt)B(t)=(-1)^n (n+D)!(1-p)^D t^D\Omega/D!$.
There are $n!$ orders left. The reversed orientation gives
the same integral. Combining with the fan mass
$1/((n!)^2(n+1)!)$ and the signed factor
$(-1)^{n+1}g^2\tau^n/(32\pi^2)^n$ gives (3). On the
configuration with $A=B=0$ the response is zero.

Since $0<p<1$ in the interior of the fan domain the moment
is positive. In the [endpoint formula](jet-threshold.md#the-fan-endpoint-moments)
the individual moments are
$$
 \mathbb E p^k
     =\frac{k!(k+1)!\,n!(n+1)!}{(n+k)!(n+1+k)!}.
$$
At $n=2$ the first three positive moments are $1/6,1/20,1/50$.
Thus $\mathbb E(1-p)^3=1-3/6+3/20-1/50=63/100$ and
$5!(63/100)/(3!\,2!\,3!)=21/20$, giving (1).

## What follows for a bulk calculation

Even a full collection of single-point tensor fields of the
indicated types is identical on the two configurations. They
stay identical after any common processing with fixed additional
data, including graphs with arbitrary numbers of vertices,
kernels and loops. Thus that procedure cannot give (3) on both.
The result concerns assignments to individual tensor fields,
with no additional independent labels of unbounded tangent
weight. Independent several-point kernels, free color indices,
or extra families of fields carrying their own unbounded tensor
labels evade this argument. In particular it does not forbid
a correspondence built from genuine multi-input contacts or
a comparison after taking cohomology.

## Reproduction

The [program](field-spin.py) counts all 1,024 fivefold exterior
supports and enumerates the substitution and color restrictions
on the finite exterior algebra for $1\le n\le4$, $0\le D\le4$.
It tests both color orientations in 460 placements through
order twenty and computes 500 rational moments through $D=24$
from the product of the odd-indexed fan parameters.

Reproduce the [record](field-spin.json) with

~~~sh
python3 -B field-spin.py | cmp - field-spin.json
~~~
