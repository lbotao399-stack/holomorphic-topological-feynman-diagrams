# A type IIA calculation of the quintic

## The bulk phase

Use the conventions of Diaconescu, Moore and Witten,
[hep-th/0005090](https://arxiv.org/abs/hep-th/0005090), §§7.1, 7.3, 7.4
(source equations `noplos`, `hovopy`, `xono`), with zero Neveu–Schwarz
two-form. For a complex $K$-theory class $x$ on a closed spin ten-manifold
$X$ the Ramond–Ramond field $G(x)$ represents
$2\pi\sqrt{\widehat A(X)}\,\operatorname{ch}(x)$, where $\widehat A$
is the Dirac genus and $\operatorname{ch}$ the Chern character.
Write $G_{2q}$ for its degree-$2q$ part. In the polarization retaining
$G_0,G_2,G_4$ the real part of the period form is

$$
\operatorname{Re}\tau(x)
=\int_X\frac{G_0G_{10}-G_2G_8+G_4G_6}{(2\pi)^2}.
$$

Juxtaposition here is the exterior product. The right hand side also
defines the extension off the chosen Lagrangian lattice. Harmonic
representatives and Chern–Weil representatives have the same closed
integral. The source phase for a summand of the theta function is

$$
\Omega(x)\exp\!\left[i\pi\left(
\operatorname{Re}\tau(x+\theta/2)-\operatorname{Re}\tau(\theta/2)
\right)\right].
$$

Here $\theta$ is the characteristic of the polarization and
$\Omega(x)=(-1)^{j(x)}$, with $j(x)$ the mod-two Dirac index for the
real bundle in $x\otimes\bar x$. In particular, a change of representative
and the choice of characteristic matter. Extract just the term quadratic
in $x$, namely $i\pi\operatorname{Re}\tau(x)$. The extra cross term with
$\theta/2$ is linear in $x$ and is outside this comparison.

## A wall carrying a bundle

Moore and Witten, [hep-th/9912279](https://arxiv.org/abs/hep-th/9912279),
§§3 and 4.3, consider a D8 wall with zero Ramond–Ramond class to its
left. Across the wall the class jumps by the Chan–Paton class. Take
this to be a rank-$N$ bundle $E$ with anti-Hermitian connection $A$,
curvature $F=dA+A^2$, and
$\operatorname{ch}_q(E)=(i/2\pi)^q\operatorname{tr}F^q/q!$.

For flat tangent connection the unshifted gauge term on the right
minus that on the left is

$$
\begin{aligned}
&i\pi\big(N\operatorname{ch}_5(E)
-\operatorname{ch}_1(E)\operatorname{ch}_4(E)
+\operatorname{ch}_2(E)\operatorname{ch}_3(E)\big)\\
&=\frac{i^6\pi}{(2\pi)^5\,5!}
\left(N\operatorname{tr}F^5
-\binom51\operatorname{tr}F\,\operatorname{tr}F^4
+\binom52\operatorname{tr}F^2\,\operatorname{tr}F^3\right)
=-\frac{\mathscr P(F)}{3840\pi^4}.
\end{aligned}
$$

This is one of the two [local solutions](README.md). Reversing the
orientation reverses its sign. In particular, $G_2G_8$ produces the
coupling whose derivative at zero trace still contributes to the tree.

For comparison, Green, Hull and Townsend,
[hep-th/9604119](https://arxiv.org/abs/hep-th/9604119), §§1, 4
(`fullwz`, `menters`, `quan`), give the Romans mass $m$ contribution
on a D8 of tension parameter $T_8$. In their string length convention
$\alpha'$ and integer mass level $\nu$,

$$
mT_8(\alpha')^5=2\pi\nu,\qquad
mT_8\frac{(\alpha'/2\pi)^5}{5!}
=\frac{\nu}{1920\pi^4}.
$$

Thus the magnitude of the single trace in the quadratic phase equals
$N/2$ in these units. For odd $N$ this is a half-integer. It cannot
be read as the bare integer Romans mass in a homogeneous region.

For local transgression take $F_t=t\,dA+t^2A^2$, $0\le t\le1$.
Invariance and the Bianchi identity give
$\partial_t\mathscr P(F_t)=5d\mathscr P(A,F_t,F_t,F_t,F_t)$.
On the slice $A^{1,0}=0$ the only term with four holomorphic
differentials has four copies of $t\partial A$. In the coordinate
frame of [the action](README.md),

$$
\begin{aligned}
\left[5\int_0^1\mathscr P(A,F_t,F_t,F_t,F_t)\,dt\right]_{(4,4,1)}
&=5\int_0^1 t^4\,dt\
d^4z\wedge\varepsilon^{ijkl}\mathscr P(A,\partial_i A,\partial_j A,
\partial_k A,\partial_l A)\\
&=d^4z\wedge\varepsilon^{ijkl}\mathscr P(A,\partial_i A,\partial_j A,
\partial_k A,\partial_l A).
\end{aligned}
$$

The equality fixes the gauge-field term for the connection normalization
of [D8 §2](../D8.md). The superfield expression is separately closed in
the twisted complex. The minimal twist and D8 geometry are as in
[Elliott, Safronov and Williams](https://arxiv.org/abs/2002.10517),
Theorems 5.1–5.2, and [Costello and Li](https://arxiv.org/abs/1606.00365),
§10.2. A derivation of the full supersymmetric wall coupling or of
the coupled open–closed quantum master equation would require further
input.

## The two lifts of the cross term

For classes $A,B$ in this paragraph, write $K(A,B)$ for the following
ordered contribution, suppressing the integral only in the integrand
calculations below,

$$
K(A,B)=\frac1{(2\pi)^2}\int_X
\left(G_0(A)G_{10}(B)-G_2(A)G_8(B)+G_4(A)G_6(B)\right).
$$

Additivity of $G$ and the complex index theorem give, with $I$ the
complex Dirac index,

$$
\begin{aligned}
\operatorname{Re}\tau(A+B)-\operatorname{Re}\tau(A)-\operatorname{Re}\tau(B)
&=K(A,B)+K(B,A),\\
\omega(A,B)=I(A\otimes\bar B)&=K(B,A)-K(A,B),\\
\Omega(A+B)&=\Omega(A)\Omega(B)(-1)^{\omega(A,B)} .
\end{aligned}
$$

The second equality uses $G_{2q}(\bar B)=(-1)^qG_{2q}(B)$ and
$\sqrt{\widehat A}^{\,2}=\widehat A$. The last equality follows
from the realification of the cross summand, as in
[hep-th/0005090](https://arxiv.org/abs/hep-th/0005090), §3.
Taking the phase of the last sign to be $-i\pi\omega$ or $+i\pi\omega$
changes the lifted cross term into $2i\pi K(A,B)$ or $2i\pi K(B,A)$.
Their difference is an integral multiple of $2\pi i$ on a closed $X$.

On two eigenvalues $x_i$ of $A$ and $x_j$ of $B$, omit the common
coefficient $-1/(3840\pi^4)$ of the gauge polynomial. The difference
between the first ordered lift and the symmetric cross term is

$$
(x_j^5-5x_ix_j^4+10x_i^2x_j^3)
-(x_i^5-5x_jx_i^4+10x_j^2x_i^3)=(x_j-x_i)^5.
$$

It gives precisely $\sigma_{ij}=-1$ for $A$ preceding $B$ in the
[stack calculation](stacks.md). The closed phase is insensitive to
the choice of lift. Local cancellation tests the consistency of these
choices across triples. In the stated product gauge theory this gives
a linear ordering.

If $A$ is an incoming rank-$n_{\rm L}$ trivial class, the first lift
adds $2n_{\rm L}\operatorname{tr}F^5$. With no other background
couplings and the same orientation, the single trace carries level
$n_{\rm L}+N/2=(n_{\rm L}+n_{\rm R})/2$ for $n_{\rm R}-n_{\rm L}=N$.
The computed residual then forces $n_{\rm L}=0$ at total rank at least
two. This inference depends on the lift and the truncation of the wall
theory. Neither the value at the wall of a discontinuous flux nor the
masslessness of the central gauge field follows from the closed index.

## Curvature and an extension test

With $p_1,p_2$ the Pontryagin classes of $TX$, use the components
through degree eight of $\sqrt{\widehat A}$,

$$
1-\frac{p_1}{48}+\frac{9p_1^2-8p_2}{23040}.
$$

Multiplication in the period form gives, with
$\operatorname{ch}_q=\operatorname{ch}_q(E)$,

$$
\operatorname{Re}\tau(E)=
\int_X\left(N\operatorname{ch}_5-\operatorname{ch}_1\operatorname{ch}_4
+\operatorname{ch}_2\operatorname{ch}_3
-\frac{Np_1}{24}\operatorname{ch}_3
+\frac{Np_1^2}{2304}\operatorname{ch}_1\right).
$$

The degree-eight terms of the square root cancel between the first two
products. The last product supplies the surviving $p_1^2$.

Take $X=(S^2)^5$ with product orientation and round metrics.
It is spin and stably parallelizable. For the integral degree-two
generator $a_i$ of sphere $i$, $a_i^2=0$ and
$\int_Xa_1a_2a_3a_4a_5=1$. For $N\ge2$ take line bundles $L,M$ with

$$
E=L\oplus M\oplus\mathbf1^{N-2},\qquad
c_1(L)=a_1+a_2,\qquad c_1(M)=a_3+a_4+a_5 .
$$

Then $\operatorname{ch}_5=\operatorname{ch}_4=0$,
$\operatorname{ch}_3=a_3a_4a_5$ and
$\operatorname{ch}_2=a_1a_2+a_3a_4+a_3a_5+a_4a_5$.
Thus $\operatorname{Re}\tau(E)=1$ and
$\exp(i\pi\operatorname{Re}\tau(E))=-1$. The continuous polynomial
alone depends on the ten-dimensional extension.

For a line the real adjoint is trivial and its index vanishes by positive
scalar curvature. For an unordered pair of summands the off-diagonal
bundle is the realification of the complex Hom bundle. Conjugation
exchanges Dirac chiralities, so its mod-two index is the complex index
modulo two. Only the $L,M$ pair contributes,

$$
I(L\otimes\bar M)=\int_X
\exp(a_1+a_2-a_3-a_4-a_5)=-1,\qquad
\Omega(E)=-1,\qquad
\Omega(E)\exp(i\pi\operatorname{Re}\tau(E))=1.
$$

This checks the unshifted product on the example. Moore and Witten's
boundary statement concerns a Pfaffian line. The polynomial computation
does not trivialize that line on general backgrounds. The
[replay](verify_levels.py) checks the coefficients, curvature terms,
and split example directly.
