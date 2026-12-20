# One-loop and two-loop lifting of the rank-two black-hole tower

In the relative holomorphic twist of four-dimensional $\mathcal N=4$
$SU(2)$ Yang–Mills theory let $O_n$ be the derivative-free primary
of [Choi et al., (3.35)](https://arxiv.org/pdf/2304.10155v4).
Here $n$ counts excitations. For the primary alone the
first quantum differential gives

$$
 [Q_1 O_0]=0,\qquad [Q_1 O_n]\ne0\quad(n\ge1)
 \qquad\text{in }H(Q_0).
$$

[Kim et al., §3.3](https://arxiv.org/abs/2606.27955) tested
$n=1,2,3$. [LLC, the $SU(2)$ census](../../../../sources/LLC_main.tex)
includes $n=1$. The proof below applies at every integer $n$ and tests
exactness in the **full relative jet complex**. It also determines the
rank on a whole family of charge sectors.

Let $Y$ count letters, $\deg_\theta$ count the total number of
odd-coordinate indices, and take all derivative-free inputs with

$$
 Y=7+2n,\qquad 0\le 3Y-\deg_\theta\le9 .
$$

| $n$ | $\dim H(Q_0)$ on these inputs | rank of $d_1=[Q_1]$ | classes surviving to all perturbative orders |
|---|---:|---:|---:|
| $0$ | 8 | 0 | 8 |
| $1$ | 20 | 8 | 12 |
| $\ge2$ | 20 | 20 | 0 |

The last column counts independent leading classes, with every
flavour component included. These counts are unsigned. In
particular at $Y=9$, a graviton multiplying a descendant survives
at the same charges where the core lifts. At $Y\ge11$ that
distinction disappears in the indicated range.

The [complete derivative-free spectrum](spectrum.md) removes the
spin cut for the classical count. At $Y=7+2n$ it gives
$8\binom{n+3}{3}$ classes. The threshold multiplet with arbitrary
graviton powers gives $8\binom{n+2}{2}$ independent all-order
survivors. [Even lengths and the nilpotent orbit](chart.md).

The [two-graviton primitive](dressing.md) determines the rank on
the **entire** derivative-free input. Every excitation $m\ge1$
lifts with zero or one graviton. With two or more gravitons the
first obstruction vanishes. Thus the rank at $Y=7+2n$ is $0,8,32$
for $n=0,1,\ge2$, respectively.

With **exactly two gravitons** the [second differential](second.md)
is injective at every positive excitation. At length 13 the 160
derivative-free classical classes split into 32 lifts at first order,
48 lifts at second order and 80 all-order survivors. Higher obstructions
with three or more gravitons remain open.

## The primary

Use the [ordered trace realization](../../../../explore/twisted-holography-N4/finiteN_k2/stable-lift/)
and the [component convention](../BPS.md). The field strength in
the trace calculation is $x_{123}$, written $f$ in the primary.
With $\xi,\chi$ from the source formula,

$$
 O_n=(f\cdot f)^n O_0+
 n(f\cdot f)^{n-1} f\cdot\xi+
 \frac{n(2n+1)}3(f\cdot f)^{n-1}\chi,\qquad n\ge1 .
$$

The four [component identities](descendants.py) are

$$
 Q_0 O_0=Q_0 O_1=Q_0(f\cdot f)\chi=0,\qquad
 3Q_0(f\cdot f)(f\cdot\xi)+2(f\cdot f)Q_0\chi=0.
$$

They imply $Q_0 O_n=0$ by the product rule. In the
$e,h,\mathrm f$ colour basis the square is
$4((x_{123}^h)^2+x_{123}^e x_{123}^{\mathrm f})$.
The [top exterior coefficient](ward.md) of $\chi$ is $7680$
in this order. After setting all $x_i$ to zero only $\chi$ contributes.
The seven-coefficient test on $\widetilde Q_1 O_n=64\pi^2 Q_1O_n$
is therefore, for $n\ge2$,

$$
 16\cdot7680\,\frac{n(2n+1)}3 (n-1)4^{n-1}t^{2n-4}.
$$

The full component expansion at $n=2,3$ gives $1638400$ and
$27525120t^2$, respectively. The [classical cancellation](ward.md)
makes every boundary invisible to this test. At $n=1$ the top
coefficient is constant. To test this case and the entire multiplet
we use a descendant.

## Odd translations and a lowering operator

For an ordered subset $J$ of the three odd coordinates, let
$x_{J,(p,q)}$ carry $p$ plus and $q$ minus derivatives. The odd
[translation](../../../../explore/twisted-holography-N4/finiteN_k2/supertranslations/)
$L_i$ adds the absent index $i$ with sign
$(-1)^{\#\{j\in J:j>i\}}$, giving zero if it is present.
For the lowering operation in slot $i$ remove a present index with
the same sign and multiply by $|J|-1+p+q$, giving zero if absent.
Both are odd derivations. The coefficient of the lowering operation
is zero whenever the resulting letter would be an undifferentiated
ghost.

Both anticommute with $\widetilde Q_0$ on relative invariants.
On the full superfield this follows from the vector fields for
translation and multiplication by $\theta^i$ times the Euler field
in all five coordinates. On the two sides of a split the Euler
degrees add. Removing the constant ghost leaves only an infinitesimal
gauge transformation for $L_i$. For the lowering operation there is
no additional term.

On inputs without jets both anticommute with $\widetilde Q_1$.
Here is a finite proof. The fan acts on exactly two letters. Its
commutator with a derivation acts on the selected pair, since the
terms on the spectators cancel. There are 21 component letters,
9 of them odd, giving $21\cdot22/2-9=222$ unordered pairs.
For each of the three slots the [coefficient calculation](descendants.py)
expands both compositions on all 222 pairs, including the jet
degree of the outputs. There are 72 nonzero cancellations for
translation and 42 for lowering, with zero residual. Hence these
operations preserve the condition $d_1=0$ on derivative-free
classes. No commutation of the lowering operation with the higher
quantum terms is needed.

For cyclic $(i,j,k)$ use the fundamental trace graviton

$$
 (w_2)^i=\operatorname{tr}(x_i x_{123}-x_{ki}x_{ij}).
$$

Direct substitution gives $Q_0(w_2)^i=Q_1(w_2)^i=L_j(w_2)^i=0$
for every translation slot (including $i$ and $k$).
The higher fans vanish by length. Multiplication by this
graviton preserves $d_1=0$ by the first-order part of the
[marked product identity](../../../foundations/bv/marked/product.md).

## Testing the last descendant

Act on $O_m$ by the translations in order $1,2,3$. Apply lowering
in slot $i$, then multiply by $(w_2)^j$. Evaluate the top exterior
coefficient at $x_{123}=h,\ x_i=0$ for all one-index letters.
For $j\ne i$ it vanishes by flavour. At $j=i$ the calculation
is the same for all three choices.

| Input | Lower the triple translate, then multiply | Multiply the triple translate by the lowered $f\cdot f$ on the left, then by the graviton |
|---|---:|---:|
| $O_0$ | $-76800$ | $-204800$ |
| $f\cdot\xi$ | $-409600$ | $-655360$ |
| $\chi$ | $-153600$ | $-245760$ |

[Exact expansion](descendants.log). Translation kills the square.
For a term with $r$ spectator squares the two columns are weighted
by $4^r$ and $r4^{r-1}$. Thus after dividing by $4^m$, the result is

$$
\begin{aligned}
 &-76800-51200m
 -\frac m4\big(409600+163840(m-1)\big)\\
 &\quad-\frac{m(2m+1)}{12}\big(153600+61440(m-1)\big)\\
 &=-2560(m+2)(2m+3)(2m+5).
\end{aligned}
$$

The top coefficient has degree $2m$ in $x_{123}$. For $m\ge1$
it is nonconstant. If the triple translate had zero $d_1$, then
the lowered product would also have zero $d_1$, contradicting
[the test](ward.md). For $m=0$ its nonzero top coefficient proves
classical non-exactness since every derivative-free boundary
contains a scalar. In particular the argument at $m=1$ proves
the level-36 lift without a finite-field rank assumption.

## Independence and survival

The eight translates of $O_n$ use each slot at most once.
For $n\ge1$ include the twelve products

$$
 (w_2)^i L_kL_j O_{n-1}\quad (j<k),\qquad
 (w_2)^i L_3L_2L_1 O_{n-1},\qquad i=1,2,3 .
$$

For the three last products, lowering in each slot gives a diagonal
matrix on the top coefficient. Lowering the graviton makes terms
containing a scalar. Thus the preceding diagonal test proves
independence in classical cohomology, and independence of their
$d_1$ images for $n\ge2$. Applying the missing translation to
each of the nine two-translation products separates the three
pairs, with signs fixed by the exterior order.

The eight core translates are independent of the products. Separate
by total odd-coordinate degree. In degree $12+6n$, three translations
kill all products but detect the core. In degree $13+6n$, two
complementary translations do the same for each one-slot translate.
In the two higher degrees only core translates occur. These arguments
also separate the images under $d_1$ when the corresponding triple
translate lifts. [The dimension calculation](band.md) rules out
further classes.

The [threshold completion](../BPS.md) is closed to all orders.
Every fan is invariant under simultaneous odd translation. Shift
the common Berezin variable and the functional-derivative kernels
by the same odd constant. Their differences and the integration
measure stay fixed, and the endpoint moments are independent of
$\theta$. On relative invariants the only omitted constant-ghost
variation is a gauge transformation at tree level. In a positive-loop
fan the output derivatives already have positive order, so no
undifferentiated ghost is produced. This gives closed completions
of the eight threshold translates. Their quantum products with
the three gravitons give completions of the twelve products at
$n=1$. No positive-order incoming differential can hit a derivative-free
class, because each order increases both holomorphic derivative
counts. This proves the table.

## Holomorphic derivatives

For either holomorphic direction, the total derivative acts
injectively on classical cohomology of positive total odd-coordinate
degree. In the plus direction use the even derivation sending
$x_{J,(p,q)}$ to $p|J|x_{J,(p-1,q)}$, zero for $p=0$.
It commutes with $Q_0$ by additivity of subset size and the binomial
product rule. Its commutator with the total plus derivative is
$\deg_\theta$. It is locally nilpotent. If a class is killed by the
total derivative, apply the lowering derivation one more time than
its highest nonzero power on the class. The resulting identity
multiplies that highest nonzero vector by the positive degree times
a positive integer. Hence the class was zero. The minus case is
identical. Total derivatives commute with the fan by translation
invariance. Consequently the nonzero $d_1$ images above remain
nonzero at every common holomorphic derivative order. This argument
does not exclude incoming differentials for derivative descendants
of the surviving states.

## Replay

Use Python with `python-flint` and `sympy` in this directory.

```sh
python3 ward.py
python3 descendants.py
python3 spectrum.py
python3 dressing.py
python3 second.py
python3 band.py
```

[Ward coefficients](ward.log) · [translated products](descendants.log) ·
[all flavour sectors](band.log). These are statements about the
boundary supercharge. Reproducing the same nonzero class from a
punctured closed-string path integral is a separate question.
