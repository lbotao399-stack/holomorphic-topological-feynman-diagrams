# Exact zero-flux cohomology at order $x^3$

Here $x$ counts $\Delta+J_3=2J$ and the levels are $(k,-k)$,
$k\ne0$. In this sector one can count the entire relative bulk
cohomology over $\mathbb C[[\hbar]]$. The three even columns count
respectively scalars, all other even classes, and their sum.

| rank | six scalars | $D$ or two fermions | even | odd | even minus odd |
|---|---|---|---|---|---|
| 1 | 16 | 12 | 28 | 24 | 4 |
| 2 | 52 | 8 | 60 | 52 | 8 |
| at least 3 | 72 | 8 | 80 | 48 | 32 |

The rows refer to trivial magnetic arrays, which at fixed **total**
topological charge zero can be only part of the index. The
[direct replay](cubic.py) works on commuting polynomial entries
of **noncommuting** matrices. See [output](cubic.log).

## 1. Jet reduction at this order

The degrees $4J$ of a scalar, odd matter letter, gauge partner,
ghost and derivative are $1,3,4,0,4$. In the relative algebra the
ghost starts with its first derivative. Every positive-loop output
has at least two derivatives by [the graph count](collision.md).
Its degree would be at least eight, whereas here $4J=6$.
So only $Q_0$ acts.

Replace each positive ghost jet by $Q_0\partial^j\mathbf B$ for
$j\ge0$. This is triangular with invertible leading coefficient
$\mathsf k$ on $\partial^{j+1}\mathbf c$. The ideal of the pairs
$(\partial^j\mathbf B,Q_0\partial^j\mathbf B)$ is differential.
Filter by powers of that ideal, finite at fixed degree. On the
associated graded the matter differential is its restriction
modulo the pairs. On the pairs the differential sends the first
entry to the second and the second to zero. The odd derivation
sending the second back to the first, divided on each positive
pair degree by that degree, contracts all positive filtration
quotients. It is equivariant, and taking constant gauge invariants
is exact by compact averaging. Hence we can compute in the quotient
by the pairs. In particular $\partial\mathbf c=\mathsf k^{-1}\mu$
there. Its action on a differentiated matter letter must be retained.

For explicit representatives use the component phases and $D$
of [BSVZ, (2.11)–(2.14)](https://arxiv.org/abs/2512.04146).
The even nonscalar invariants are the four choices of $i,p$ in
each of
$$
 \operatorname{Tr}(B_p D A_i),\quad
 \operatorname{Tr}(A_i D B_p),\quad
 \operatorname{Tr}(\psi^A_i\psi^B_p).
$$
With the doublet conventions of [the collision proof](collision.md),
varying the last one gives
$$
\begin{aligned}
 \frac{k}{4\pi\mathrm i}\mathcal Q\operatorname{Tr}(\psi^A_i\psi^B_p)
 &=\operatorname{Tr}\big[
 \psi^B_p(B_1 A_i B_2-B_2 A_i B_1)\\
 &\hspace{31mm}+\psi^A_i(A_1 B_p A_2-A_2 B_p A_1)\big].
\end{aligned}
$$
The four antisymmetrizations in (2.14) give the negative of the
right side for $k\mathcal Q\operatorname{Tr}(B_p D A_i)/(4\pi)$.
The sum of the first two operators is the derivative of a closed
trace. Thus the eight closed combinations at $N\ge2$ can be taken as
$$
 D\operatorname{Tr}(A_i B_p),\qquad
 \operatorname{Tr}(\mathrm i B_p D A_i+\psi^A_i\psi^B_p).
$$
The four displayed variations are independent for $N\ge2$.
Each contains its own single trace with specified $\psi^A_i,B_p$
and ordered $A_1,A_2$. The two-pair trace basis is independent by
the distinct-colour argument in [§3](fortuity.md).
They vanish at $N=1$. Odd operators at this degree can only have
one fermion and three scalars. They vary to pure scalar operators,
so none of the even nonscalar combinations is exact.

## 2. The middle cohomology

For $N\ge2$ there are $2^4$ single and $2^4$ double traces
with an $A$ fermion,
$$
 \operatorname{Tr}(\psi^A_i A_j B_p A_l),\qquad
 \operatorname{Tr}(\psi^A_i A_j)\operatorname{Tr}(B_p A_l),
$$
and the same number with a $B$ fermion. This gives 64 independent
words. The diagonal counts are $2\cdot2\cdot3\cdot2=24$ on the
same brane and $2\cdot2\cdot2\cdot4=32$ with the scalar pair on
another brane. At rank one only the 24 remain.

The free six-scalar counts are 16, 60 and 84. To obtain them,
decompose the colour permutations of three copies of $A$ and
three copies of $B$. In order of partitions $(3),(2,1),(1,1,1)$
the three permutation representations are the trivial,
two-dimensional standard and sign representations of
$\mathfrak S_3$. The flavour character of three doublets at
the identity, a transposition and a three-cycle is $(8,4,2)$
by counting fixed basis tensors, hence four trivial plus two
standard representations. For each pair of colour types the
multiplicity of the symmetric $A$ block is the multiplicity
of the trivial representation in their product with this flavour
character. Using standard times standard equal to the sum of
all three types gives
$$
 \begin{pmatrix}4&2&0\\2&6&2\\0&2&4\end{pmatrix}.
$$
Only diagrams with at most $N$ rows survive antisymmetrization.
The $B$ block is dual in colour. Sum the squares of the surviving
entries to obtain $16$, $16+4+4+36=60$, and $60+4+4+16=84$.

The scalar quotient by the image is the [conifold ring](baryons.md),
since one odd slot imposes precisely one cyclic derivative and
invariants lift by averaging. The three possible brane occupation
patterns give
$$
 16,\quad 16+9\cdot4=52,\quad
 16+9\cdot4+\binom{6}{3}=72 .
$$
Thus the ranks out of the odd space are $0,8,12$ and the ranks
into it are $0,4,4$. Subtraction gives $24,52,48$.

By [the lifting theorem](fortuity.md) the closed diagonal images
for $N\ge2$ have dimensions $56-4$ and $56-8$. Indeed the trace
condition at degree one ranges over the four $A_i B_p$ at the
collision, and at $N\ge3$ also their four spectator sums.
Both are attained by radial fields as calculated below.
The diagonal image thus has **exactly** the cohomology dimension
at every rank. There is no additional odd kernel here.

## 3. The accidental current

Let $C_s$ be the brane value of
$\epsilon^{ij}(\psi^A_i A_j+\psi^B_i B_j)$.
For a quadratic $f$ consider the two diagonal expressions
$$
 S_f=\sum_{\substack{s=1\\\mathrm{branes}}}^N C_s f(Y^{(s)}),
 \qquad
 D_f=\sum_{\substack{1\le s,t\le N,\ s\ne t\\
                  \mathrm{ordered\ brane\ pairs}}} C_s f(Y^{(t)}).
$$
Here $D_f$ names the different-brane term. For the linear
combination $a S_f+b D_f$ the Jacobian of the relative displacement is
$$
 M=\left((a+b) f(X)+ b\sum_{\substack{s=3\\\mathrm{spectators}}}^N
 f(Y^{(s)})\right)1_4+(a-b)X(\mathrm df)_X .
$$
Since $(\mathrm df)_X X=2f(X)$,
$$
 \operatorname{tr} M=(6a+2b) f(X)
          +4b\sum_{\substack{s=3\\\mathrm{spectators}}}^N f(Y^{(s)}).
$$
For a nonzero neutral $f$ this forces $a=b=0$ at $N\ge3$,
and $b=-3a$ at $N=2$. At rank two the diagonal value of BSVZ
(4.28) is exactly
$$
 \boxed{\displaystyle
 S_f-\tfrac34 p(C)p(f)=\tfrac14(S_f-3D_f).}
$$
Here $p$ sums both brane labels. The [matrix check](cubic.log)
also verifies their particular lift off the diagonal, including
its failure at rank three. For charged $f$ the extension uses
[enhanced flavour and the index](completion.md).
