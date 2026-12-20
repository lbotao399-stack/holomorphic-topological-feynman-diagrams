# Determination by the first transverse commutator

Consider the associative algebra of line modes in the formal
disc description. Here is a rigidity result with explicit input
hypotheses. Take $K\ge2$. Work either with traceless colours
on a commutative branch, or with all matrix colours over the
[polynomial surface](bulk.md), completed in positive parameter
degree. Use the algebra of **polynomial** modes at each
parameter order.

Suppose the following hold.

1. The ordered monomials lift the Poincaré–Birkhoff–Witt basis
   of the enveloping algebra of matrix polynomial currents on
   $\mathbb C^2$. There is a compatible locally finite rational rotation action on the
   two coordinates, with $\hbar,e,\alpha$ of determinant weight
   one in the mode convention. In particular parameter degree
   $k$ has bidegree $(k,k)$.
2. The commutator of the mode for $zX$ with the mode for $w^nY$
   has the classical term for $zw^n[X,Y]$ and the following
   first-order terms in the symmetrized basis. The length-one
   term is $nw^{n-1}$ times the trace dual of
   [$J_1(X,Y,\cdot)$](coproduct.md). The length-two term is the
   [ordered heat jump](jump.md). There is no multiple of the unit
   and no term of length three or higher at this order. Here order one includes the derivative cubic.

Then the algebra is uniquely the [regular GRZ algebra](regular.md)
in these generators, with the corresponding traceless factor in
the first case. In the full case no inversion of $e$ is required.
The statement also applies with an independent free scalar
factor at $e=0$. These conclusions use $\epsilon_1=\hbar/(4\pi^2)$
and $\epsilon_2=2\alpha-K\epsilon_1/2$.

## Proof

Use lifts transforming as the original symmetric powers of
the two-dimensional coordinate representation. They exist by
complete reducibility at each finite parameter truncation.
The compact rotation group suffices. On polynomial coordinates
its covariance extends to the complexified action. In total
degree $d$ an ambiguity at parameter order $k>0$ would take
values in words of total coordinate degree $d-2k$, all of
whose $SL_2$ highest weights are at most $d-2k$. They cannot
receive a map from the degree-$d$ symmetric power. The lifts
are therefore unique. The same argument works with arbitrarily
many constant colour modes, since their coordinate weight is zero.

A commutator of two pure $w$ modes has zero $z$ degree and hence
is the undeformed current bracket. The commutator of $zX$ with
$w^nY$ has $z$ degree one. Therefore hypothesis 2 gives the
**exact** commutator. Together with the pure $w$ bracket it
determines every bracket with a linear current as one input.
Indeed the orbit of the two tensors
$$
 z\otimes w^n,\qquad w\otimes w^n
$$
spans $\mathbb C^2\otimes\operatorname{Sym}^n\mathbb C^2$.
For $n>0$ the latter tensor generates the highest summand,
and the first projects nontrivially to the other by one
alternating contraction. For $n=0$ there is just one summand.
Constant colour actions follow in the same way. All formulas
so obtained are fixed expressions in words before ordering.

Every traceless mode of positive degree is a Lie polynomial
in the linear traceless modes. For a linear polynomial $l$,
pure-power brackets in that direction give
$$
 [T(l X),T(l^j Y)]=T(l^{j+1}[X,Y]).
$$
Here $T(fX)$ denotes the mode indexed by the polynomial $f$
and colour $X$, with the physical scalar identification if needed.
Pure powers span and the traceless algebra is perfect. Repeatedly
use Jacobi and the derivation rule on words. This determines
the bracket of a traceless generator with any generator.
Every correction of positive parameter degree lowers the
total coordinate degree of the word by at least two.

For the full family, a bracket of a linear traceless generator
with a scalar generator is divisible by $e$ as a word,
by (3) and (6) in [the colour calculation](coproduct.md).
Its quotient has only traceless linear output, where linear
here means length one. Jacobi therefore gives the factor $e$
for every traceless generator against a scalar. To obtain the
remaining brackets choose $X$ traceless with
$\operatorname{tr}(X^2)\ne0$. In
$$
 [T(zX),T(w^{n+1}X)]
$$
the classical term vanishes. The scalar term is
$(n+1)e\operatorname{tr}(X^2)T(w^n1)/K$.
Every other term has positive parameter degree and is a word
entirely in traceless generators. Commute the displayed equality
with an arbitrary scalar mode. The two Jacobi terms on the left
are divisible by $e$ as words, as are all the computed terms
on the right. Cancel $e$ by freeness. After cancellation the
order-zero part vanishes. Indeed the inner quotient from a
linear bracket with a scalar has colour $X$, and in the other
Jacobi term the classical action of $T(w^{n+1}X)$ on a mode
of colour $X$ vanishes. More explicitly, the leading term of
$[T(w^{n+1}X),T(g1)]/e$ has colour $X$. This follows by
writing $X$ as a commutator and applying the ordinary product
rule for the Poisson bracket at leading order. The induction
uses
$$
 \{f h,g\}=f\{h,g\}+h\{f,g\},\qquad \{z,w\}=1 .
$$
Thus the scalar bracket, too, is fixed and all its corrections
strictly lower coordinate degree. Rotate to obtain all first
scalar arguments.

To order an arbitrary word, swap an inverted adjacent pair.
The swap reduces inversions. A classical commutator reduces
length, while a positive-order term reduces total coordinate
degree. Induction in the order (coordinate degree, length,
inversions) terminates. Hence the same ordered coefficients
hold in any two algebras meeting the hypotheses. The GRZ
algebra meets them by [the ordered basis](regular.md) and
[(A3) in symmetric products](coproduct.md). Its classical
specialization has the current bracket by the pure-power
and first-mode argument above, or by GRZ Corollary 2 on the branch
$\epsilon_1=0,\ e=\epsilon_2$ followed by $e=0$.
The ordered basis proves the isomorphism.

## What this fixes about fusion

Any continuous algebra homomorphism over the parameter ring
giving fusion with the two pure
linear modes and the constant modes as in [the graphs](kernels.md)
is fixed on the traceless algebra by the Lie generation argument.
Over the full family it is also fixed on the scalar inputs
by the same commutator giving $eT(w^n1)$, or its rotation
expressed in the generators. The target must be separated in parameter degree and
$e$-torsion free. For the latter conclusion one needs the two linear
traceless modes in both directions, as supplied by $z,w$.
In the separate free scalar theory the translated primitive
coproduct follows by specialization or absence of mixed graphs.
The first modes and the homomorphism condition alone do not
determine that coproduct on the independent scalar generators.

This proves uniqueness **if** a fusion prescription defines
a homomorphism. Existence in the regular algebra follows from
the GRZ coproduct. Direct evaluation of the mixed Wilson graphs
was made through $z^2h(w)$ for every polynomial $h$. The
argument does not assume convergence of position-space diagrams
for arbitrarily many colliding quantum lines.
