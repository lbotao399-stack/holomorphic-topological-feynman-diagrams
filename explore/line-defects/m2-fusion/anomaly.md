# The local one-loop test for M2 symmetries

Use the [traceless line factor](derivations.md) with $K\ge2$ on
either $e=0$ branch. The loop parameter is $\epsilon_1=\hbar/(4\pi^2)$.
At $\epsilon_1=0$ every polynomial vector field
$P\partial_z+Q\partial_w$ acts on the polynomial labels of the currents.
It lifts through one loop exactly when
$$
 \partial_zP+\partial_wQ=0 .
$$
In that case the field lifts to every order. This uses no degree
bound on quantum corrections beyond polynomial words at each order.

## A measurement at each point

Use the constant colour Casimir $C_2$ and trace basis $X_i$ of the
[equal-colour identity](modules.md). At a point $p=(p_z,p_w)$ take
the centred linear labels $l=z-p_z$ and $m=w-p_w$.
The exact identity is
$$
 \sum_{\substack{1\le i<K^2\\\mathrm{trace\ basis}}}
 [T(l X_i),T(m X_i)]=-K\epsilon_1 C_2 .                         \tag{1}
$$
Indeed the constant shifts commute with the jet of the same colour.
A classical inner term always lifts by lifting its implementer.
Subtract it using the [classical classification](derivations.md).
A proposed derivation $\delta$ modulo $\epsilon_1^2$ now has
$$
 \begin{aligned}
 \delta T(l X)&=T(PX)+\epsilon_1 B_l(X),\\
 \delta T(m X)&=T(QX)+\epsilon_1 B_m(X),\\
 \delta T_{0,0}(X)&=0\pmod{\epsilon_1}.
 \end{aligned}
$$
The two $B$'s may be arbitrary classical words.

Apply $\delta$ to (1), extract the first coefficient in the
ordered basis and **then** evaluate classical currents
$aX\mapsto a(p)X$ in the enveloping algebra of $\mathfrak{sl}_K$.
Evaluation is used only on the classical fibre. The commutators
containing either $B$ vanish there, since $l(p)=m(p)=0$.
The differentiated right side is zero through this order.

In $[T(PX_i),T(mX_i)]$ a centred homogeneous term of degree $d$
in $P$ gives first-order words of total centred jet degree $d-1$.
This follows from [GRZ (A2)–(A3)](https://arxiv.org/abs/2309.16929v3)
by translation and rotation, or from the [two-input jump](jump.md).
Indeed a single contraction removes one $z$ and one $w$.
Translations are exact by (A2), and classical reordering preserves
total centred degree. The zeroth-order bracket is zero for equal
colours. Hence only the linear Taylor terms survive. The term along
$m$ commutes with itself. The sum in (1) leaves precisely
$-K\partial_zP(p)C_2$. The second commutator gives
$-K\partial_wQ(p)C_2$. The resulting condition is
$$
 \boxed{\displaystyle -K(\partial_zP+\partial_wQ)(p)\, C_2=0.}   \tag{2}
$$
In the defining colour representation $C_2=(K-1/K)1$.
The scalar signal is $-(K^2-1)(\partial_zP+\partial_wQ)(p)$.
For a dilation it is $-2(K^2-1)$.

Conversely, vanishing at every $p$ gives a polynomial Hamiltonian
by the homogeneous formula in the [classification](derivations.md).
Its divided commutator $D_f$ is an exact lift.
For a continuous $\mathbb C[[\epsilon_1]]$-linear derivation,
subtract that lift and a lift of its classical inner part. Divide
the remainder by $\epsilon_1$ using the free ordered basis.
Iteration gives a series of $D_f$'s plus a single inner derivation.
For uniqueness reduce an inner equality at the first nonzero order
of the Hamiltonians modulo constants. Lower coefficients of the
implementer can be removed successively since the classical centre
is scalar. The reduced equality contradicts classical outerness.
This proves the continuous assertion in the classification.

## Which obstruction classes are killed by the loop parameter?

Use continuous relative Hochschild cohomology, with cochains
multilinear over $\mathbb C[[\epsilon_1]]$ on the completed algebra.
In degree two it records bilinear cocycles modulo changes by
coboundaries. Its entire torsion submodule is
$$
 \boxed{\displaystyle
 \ker(\epsilon_1:HH^2\longrightarrow HH^2)
 =\operatorname{tors} HH^2
 \ \cong\ \mathbb C[z,w] .}                                    \tag{3}
$$
The polynomial labelling an obstruction is the classical divergence.
This does not determine the torsion-free part.

In detail, write $b$ for the Hochschild differential. For a linear
map $L$ its value is
$$
 (bL)(a,c)=aL(c)-L(ac)+L(a)c .
$$
Reducing continuous cochains modulo $\epsilon_1$ gives all classical
cochains. Lift their values on tuples of ordered basis elements
coefficient by coefficient and extend by continuity. This works
because each input has a finite polynomial at each order and the
number of inputs is finite. The kernel is exactly $\epsilon_1$
times the cochains by freeness at each finite truncation.

For any classical derivation choose a linear lift $L$ and take
the class of $bL/\epsilon_1$. It is closed by $b^2=0$.
Changing the lift adds a coboundary. Its class vanishes exactly
when the classical derivation lifts, by subtracting $\epsilon_1$
times a primitive from $L$. Every class killed by $\epsilon_1$
arises this way. Indeed if a two-cocycle $F$ satisfies
$\epsilon_1 F=bL$, then $L$ reduces to a derivation.
Thus the kernel in (3) is the space of polynomial fields modulo
Hamiltonian fields. Divergence identifies this quotient with
all polynomials, since each admits a polynomial primitive in $z$.

Moreover reduction to classical degree-two cohomology is **injective**
on that kernel. For the reduced cocycle, take $F(a,c)-F(c,a)$ on the
pairs $(a,c)=(T(lX_i),T(mX_i))$, sum over the trace basis and evaluate
at $p$. On every classical coboundary the result is zero since
the two labels vanish at $p$ and the classical brackets vanish.
On $bL/\epsilon_1$ the result is exactly the left side of (2).
Thus no nonzero class killed by $\epsilon_1$ is divisible by
$\epsilon_1$. A class of minimal annihilating power $j>1$ would
give such a class by multiplying by $\epsilon_1^{j-1}$.
All nonzero series are a power of $\epsilon_1$ times a unit.
This proves (3).

In particular the result distinguishes a first-order obstruction
at each point from a possible obstruction appearing only at
higher orders. For these symmetries the first-order test is complete.
