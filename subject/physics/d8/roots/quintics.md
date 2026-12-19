# All invariant D8 quintics, including arbitrary products of traces

**[P+C]** Use the [same local equation](README.md) through $\hbar^2$
with the defining trace metric on $\mathfrak{gl}_N$. Allow every
conjugation-invariant degree-five polynomial, with complex coefficients.
At a fixed rank, identify polynomials equal by trace identities. The
common coefficient $1/(3840\pi^4)$ is kept outside $\mathscr P$.
Write $X=Y+u\mathbf1$, with $\operatorname{tr}Y=0$ and
$u=\operatorname{tr}X/N$. For scalar coefficients $A,B,C,D,E,F,G$ use

$$
\begin{aligned}
\mathscr P(X)={}&AN\operatorname{tr}Y^5
+B\operatorname{tr}Y^2\operatorname{tr}Y^3
+u\left(CN\operatorname{tr}Y^4+D(\operatorname{tr}Y^2)^2\right)\\
&+ENu^2\operatorname{tr}Y^3+FNu^3\operatorname{tr}Y^2+G N^2u^5 .
\end{aligned}
$$

To see completeness, restrict to diagonalizable matrices with distinct
eigenvalues, a dense set. The symmetric polynomials on the traceless
diagonal are freely generated in degrees $2,\ldots,N$ by the traces,
by the elementary symmetric generators and Newton identities.
Omit terms containing a trace of $Y$ above degree $N$ in this basis.
For example $\operatorname{tr}Y^5=\frac{5}{6}\operatorname{tr}Y^2
\operatorname{tr}Y^3$ for $N\le4$, and $\operatorname{tr}Y^4=
\frac{1}{2}(\operatorname{tr}Y^2)^2$ for $N\le3$.

## Solution set

Let $\epsilon,\eta$ independently take values $+1,-1$. Dashes denote
omitted coordinates.

| $N$ | $A$ | $B$ | $C$ | $D$ | $E$ | $F$ | $G$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $N\ge5$ | $\epsilon$ | $10\epsilon$ | $0$ | $30\eta$ | $0$ | $20\eta$ | $6\eta$ |
| $5$ only, additional | $-7\epsilon$ | $30\epsilon$ | $0$ | $30i\eta$ | $0$ | $20i\eta$ | $6i\eta$ |
| $4$ | — | $40\epsilon/3$ | $0$ | $30\eta$ | $0$ | $20\eta$ | $6\eta$ |

The first row is the [Ramond–Ramond polynomial](phase.md) up to overall
sign and reflection of the central field $u\mapsto-u$. The latter is a
Lie algebra isometry that preserves the classical action. The second
row is genuinely different. Its central and traceless couplings have
a relative factor $i$, so no common phase makes all coefficients real.
For $N=4$ the first row reduces to the third by the trace identity.

At $N=3$, omit $A,C$. Every solution satisfies

$$
36 B^2-4 D^2=2025 .
$$

For each point of this conic the remaining choices are

| Condition | $E$ | $F$ | $G$ |
|---|---:|---:|---:|
| $D=0$ | $0$ | $0$ | arbitrary |
| $D\ne0$ | $0$ | $2D/3$ | $D/5$ |
| $D\ne0$ | $4B\pm30$ | $4D/3$ | $4D/15-3E^2/(40D)$ |

In particular $D=0$ gives the decoupled traceless coefficient
$|B|/(3840\pi^4)=1/(512\pi^4)$. At $D=30$ the second row allows
$B=25/2$, as in the full D8 solution. These two points have different
internal contractions with the central field.

At $N=2$ only $D,F,G$ remain. The whole condition is
$8DF-20DG-3F^2=0$. At $N=1$ the only coefficient $G$ is arbitrary.

## Exact polynomial test

By [diagonal injection](stacks.md) it suffices to evaluate the
first-jet residual on every pair of diagonal matrices. The test is
invariant under $SL_2$ acting on this pair, since each minor is.
Rotate their two central coordinates to $(u,0)$, which also covers
the zero pair. Denote the traceless diagonals by $x,y$. Thus
$Y=\operatorname{diag}(x_i+z y_i)$ for an auxiliary scalar $z$.
For quartic polynomials $P,Q$ let $P_k,Q_k$ denote their coefficients
of $z^k$. The polarization of the fourth power of the wedge is

$$
\langle P,Q\rangle=
\sum_{\substack{0\le k\le4\\ \mathrm{quartic\ coefficients}}}
\frac{(-1)^k}{\binom4k}P_k Q_{4-k}.
$$

Indeed, on $(x_i+zy_i)^4,(x_j+zy_j)^4$ this gives
$(x_i y_j-y_i x_j)^4$. Write $P_i(z)$ for the derivative of
$\mathscr P$ in the $i$th diagonal entry of $Y$ before imposing
tracelessness, $P_{\rm tr}=\operatorname{tr}\operatorname{diag}(P_i)$,
and $P_u(z)=\partial_u\mathscr P$. The inverse of the trace metric
projects the first derivatives to traceless matrices and gives
$1/N$ on the central coordinate. The condition is

$$
\begin{aligned}
0={}&
\sum_{\substack{i<j<k\\ \mathrm{eigenvalue\ triples}}}
\big((x_i-x_k)(y_j-y_k)-(x_j-x_k)(y_i-y_k)\big)^4\\
&+\frac1{50}\left(
\sum_{\substack{1\le i\le N\\ \mathrm{trace\ metric}}}
\langle P_i,P_i\rangle-
\frac{\langle P_{\rm tr},P_{\rm tr}\rangle}N+
\frac{\langle P_u,P_u\rangle}N\right).
\end{aligned}
$$

The factor is $120^2/(2\cdot 14400\cdot 5^2)$. The
[exact calculation](verify_quintics.py) multiplies this equation by
$600N$ and extracts the quadratic monomials in the couplings and the
constant.

### Ranks two through five

Eliminate the last traceless entry in each vector. The equation is
homogeneous of degree four in $(x_1,\ldots,x_{N-1},u)$ and independently
of degree four in $(y_1,\ldots,y_{N-1})$. In each list take every
tuple of nonnegative integers summing to four. This is an exact test.
On the hyperplane of sum four, eliminate the last variable. The
remaining grid has sum at most four. Products of binomial polynomials
$\binom{z_i}{k_i}$ with total lower index at most four form a basis
there. Evaluation in increasing total degree gives a triangular
matrix with unit diagonal, since each $z_i$ must be at least $k_i$
for a nonzero value on the grid. Homogeneity extends the identity off
the hyperplane. Apply the argument to both lists. Simultaneous
permutations of the first $N-1$ eigenvalue pairs give equal rows.

| $N$ | Grid orbits | Row rank |
|---|---:|---:|
| 2 | 5 | 1 |
| 3 | 39 | 4 |
| 4 | 101 | 8 |
| 5 | 159 | 11 |

At three the remaining three equations after the conic are

$$
\begin{aligned}
0&=144BE+32D^2-120DG-27E^2-18F^2,\\
0&=E(4D-3F),\\
0&=16DF-40DG-3E^2-6F^2.
\end{aligned}
$$

Subtract three times the last from the first. At $E=0$ this gives
$16D(2D-3F)=0$. At $E\ne0$ the last equation excludes $D=0$, and
$F=4D/3$ gives $(E-4B)^2=16B^2-16D^2/9=900$.
At ranks four and five the rational lexicographic Gröbner bases
in the displayed coupling order give $C=E=0$, $D=5G$, $3F=10G$ and

$$
\begin{aligned}
N=4:\qquad &9B^2=1600,\qquad G^2=36,\\
N=5:\qquad &1080 A=(5G^2-72)B,\quad
9B^2+100G^2=4500,\quad G^4=1296 .
\end{aligned}
$$

The replay also substitutes the extra rank-five solution in the
unreduced grid.

### All higher ranks

For necessity take the twelve specified pairs of six-entry traceless
diagonals in [the replay](verify_quintics.py) and append $N-6$ zeros
to each diagonal. Keep $N$ symbolic. In the bare sum, each new position
adds the sum of fourth powers of the pair minors on the six entries.
Two new positions in one triangle give zero. In the tree each extra
unprojected traceless derivative vanishes. The two projection terms
use the actual rank $N$.

Take the twelve columns
$A^2,AB,AC,AE,B^2,BC,BE,C^2,CE,CF,D^2,DF$.
Their determinant is a nonzero integer times $N^{19}$.
The exact integer appears in [the log](replay.log). The full polynomial
matrix equals this square submatrix times the constant reduced matrix
at six, checked by polynomial multiplication. In particular the
following necessary equations hold at **every** $N\ge6$,

$$
\begin{aligned}
&B^2=100,\quad D^2=900,\quad 6BC=DE,\quad
E(6C+4D-3F)=0,\quad 15AB-CD=150,\\
&24BE-20DG+3E^2-3F^2+4800=0,\\
&8DF-20DG+3E^2-3F^2=0 .
\end{aligned}
$$

If $E\ne0$, subtract the last two equations and substitute
$3F=DE/B+4D$. This gives

$$
0=\left(24B-\frac{8D^2}{3B}\right)E+
4800-\frac{32D^2}{3}=-4800.
$$

Hence $E=C=0$, $A=B/10$, $F=600/D$, $G=D/5$.
For sufficiency the [explicit primitive](primitive.json) works at
every rank, and reflection of the centre transports the primitive.
Thus the twelve necessary tests leave exactly the solutions already
proved sufficient. No extrapolation from consecutive ranks is used.
