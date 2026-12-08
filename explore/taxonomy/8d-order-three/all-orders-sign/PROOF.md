# The sign of every eight-dimensional rooted operator

The graph and current notation is the existing notation of
[the eight-dimensional calculation](../README.md),
[the heat-kernel proof](../../../six-d-Q3/all-orders/all_orders.tex) and
[the kernel conventions](../../../../code/htk/CONVENTIONS.md).
The order-$n$ graph has $N=3n+1$ bulk vertices, $E=4n+1$ edges and $n+1$
spokes. Edges are ordered from $0$ to $E-1$; the root is fixed. The scalar
kernel used by the native ordered Wick operator is

$$I_\Gamma=(-1)^{n(n+1)/2}K_\Gamma.$$

**Result.** In the existing normalization $\epsilon_0=\epsilon_1=1$,

$$
\boxed{\epsilon_n=(-1)^{n(n-1)/2},\qquad
\kappa_\Gamma=\frac{(-1)^{n(n-1)/2}}{|\operatorname{Aut}(\Gamma,r)|}.}
$$

The classical graph retains its separate cubic slot factor $1/2$. The result
fixes the sign of every finite-current operator. It does not evaluate all of
their scalar integrals.

## 1. The ordinary marked four-dimensional form

Use the grounded incidence matrix $B$, the sources $\lambda_v$, the
Laplacian $L=B^{\mathsf T}t^{-1}B$ and the original currents

$$y=t^{-1}BL^{-1}\lambda.$$

For a spanning tree $T$, its ordered cotree is $c_1<\cdots<c_n$.
The fundamental cycle matrix is $C_T$, its cycle matrix is
$M_T=C_T\operatorname{diag}(t)C_T^{\mathsf T}$, and
$U=\det M_T=\det L\prod_e t_e$. The same cotree currents as in the
six-dimensional proof are $Y_{s,\mu}=y_{c_s,\mu}$, with
$J_{(s,\mu),e}=\partial Y_{s,\mu}/\partial t_e$, the rows ordered first by
$s$, then by the four original holomorphic coordinates.

For a heat mark $j$, let $\mathcal E_j$ be the coefficient of
$\bigwedge_v d^4\bar x_v$ in the edge-ordered exterior product with
$\iota_{y_e}d^4\bar y_e$ on each $e\ne j$ and $d^4\bar y_j$ on edge $j$.
Here $d\bar y_e=B_{ev}d\bar x_v$ denotes the edge displacement differential;
the coefficient $y_e$ is the current just specified. Then

$$\boxed{\mathcal E_j=U^4\det J^{(\widehat j)}.}$$

**Proof.** In the $e$th contracted factor choose its omitted coordinate
$\mu_e\in\{1,2,3,4\}$, with coefficient
$(-1)^{\mu_e-1}y_{e,\mu_e}$. The undeleted rows of $B\otimes1_4$ have
cardinality $4N$. The complementary-minor identity pairs them with the
$E-1=4n$ deleted columns of $C_T\otimes1_4$. Its constant is

$$\varepsilon_T^{16}(\det B_T)^4=1.$$

The number of retained rows after the deleted row $(e,\mu_e)$ is

$$4-\mu_e+3(E-1-e)+\mathbf1_{e<j}.$$

Including the contraction signs, the total exponent is

$$
\sum_{e\ne j}\left(\mu_e-1+4-\mu_e+3(E-1-e)+\mathbf1_{e<j}\right)
=3\binom E2+4j.
$$

Since $E=4n+1$, the exponent is even. Multilinearity therefore gives

$$\mathcal E_j=\det[(C_T)_{se}y_{e,\mu}]_{(s,\mu),e\ne j}.$$

Differentiating $C_T(t\circ y)=0$ and using
$B^{\mathsf T}y=\lambda$ gives, at fixed original sources,

$$
(C_T)_{se}y_{e,\mu}
=-\sum_{s'}(M_T)_{ss'}J_{(s',\mu),e}.
$$

The determinant of $-(M_T\otimes1_4)$ is
$(-1)^{4n}U^4=U^4$. This proves the marked identity without any assumption
about the sources or the graph's scalar periods.

## 2. Restoring the graded contraction operators

In the native odd-cotangent algebra the vertex
$\frac16V_{ABC}\phi^A\phi^B\phi^C$ is even: each nonzero term has two
odd fields $c$ and one even field $\gamma$. The pairing is odd, so every
nonzero edge derivative
$G^{AB}\partial_{\phi^A_t}\partial_{\phi^B_h}$ is odd. The bosonic
propagator is a three-form and the bosonic heat kernel is a four-form.
Consequently a full propagator contraction is even and a heat contraction
is odd. Holomorphic derivatives preserve all these parities.

Keep the heat contraction in its original edge slot. To put all bosonic
form factors before all edge derivatives, the derivative of each earlier
edge crosses the three-form of each later non-heat edge. The sign is

$$
(-1)^{\sum_{e\ne j}e}
=(-1)^{\binom E2-j}
=(-1)^j.
$$

The residual edge derivatives have exactly the native convention: edges
act from last to first, with the head derivative before the tail derivative.
Their action, including every field and color Koszul sign, is therefore
unchanged. The sign above is external to that native contraction and must
be included once.

The heat contribution on the $j$th Schwinger face is consequently

$$(-1)^jU^{-4}\mathcal E_j=(-1)^j\det J^{(\widehat j)}.$$

The projective orientation is
$\iota_{\sum_e t_e\partial_{t_e}}\bigwedge_e dt_e$.
Because each current is homogeneous of degree zero in $t$,

$$
\bigwedge_{s=1}^{n}d^4Y_s
=D(t)\,\iota_{\sum_e t_e\partial_{t_e}}\bigwedge_e dt_e,
\qquad
(-1)^j\det J^{(\widehat j)}=t_jD(t).
$$

Thus the signed heat faces glue with the original orientation. Changing
from the four coordinate blocks to the $n$ cotree blocks has sign
$(-1)^{\binom42\binom n2}=1$; the four copies of
$\psi=-M_TdY$ contribute $(-1)^{4n}=1$. Hence
$\bigwedge_s d^4Y_s$ is precisely the integrand of $K_\Gamma$ in the
existing convention.

This is a calculation of the total form-versus-operator sign. The unsigned
marked exterior identity by itself would miss the factor $(-1)^j$.

## 3. The Gaussian constant at every order

Use the heat normalization of the existing all-order argument, now in four
complex dimensions:

$$
K_t=k t^{-4}e^{-|y|^2/4t}d^4\bar y,\qquad
P_t=k t^{-5}e^{-|y|^2/4t}\iota_{\bar y}d^4\bar y,
\qquad \bar\partial P_t=-\partial_tK_t.
$$

Write $\Omega_v\wedge d^4\bar x_v=c_\Omega d^8x_v$ and retain the existing
$A_0$ for the integral of a single heat kernel. Here
$c_\Omega=16$ in the ordered Euclidean convention and
$A_0=k c_\Omega(4\pi)^4$. Completing the square gives

$$
\int\prod_vd^8x_v\,
e^{-\bar x^{\mathsf T}Lx/4+\lambda^{\mathsf T}x}f(\bar x)
=(4\pi)^{4N}(\det L)^{-4}f(4L^{-1}\lambda).
$$

Thus $\bar y^{\rm cl}_e=4t_ey_e$. Since the vertex volumes and their
antiholomorphic four-forms are even, gathering the vertex measures adds
no sign. The scalar multiplier is exactly

$$
\begin{aligned}
k^{4n+1}4^{4n}(4\pi)^{4(3n+1)}c_\Omega^{3n+1}
&=A_0^{4n+1}4^{4n}(4\pi)^{-4n}c_\Omega^{-n}\\
&=A_0\left(\frac{A_0^4}{c_\Omega\pi^4}\right)^n.
\end{aligned}
$$

With $A_0=1$ and $c_\Omega=16$ this is $(16\pi^4)^{-n}$.
An interaction normalization contributes its common factor to the
$3n+1$ vertices; this also has one constant times a geometric $n$th
power and does not alter the result after fixing the classical and
one-loop conventions.

## 4. Cubic slots, labels, the classical operator

The native tensor $V$ is graded symmetric in its three field slots.
Interchanging two slots changes the tensor and its field word by the
same Koszul sign; the total vertex is unchanged. At positive order a
bulk vertex has degree two or three. The numbers of slot assignments
are respectively $3!/(3-2)!=6$ and $3!/(3-3)!=6$, cancelling its factor
$1/6$. At $n=0$ the single degree-one vertex has $3!/(3-1)!=3$
assignments, giving its factor $1/2$.

Every integrated component vertex is even. Permuting the $N$ vertex
labels has no residual sign. The full propagator contractions commute,
and moving the unique odd heat contraction past an even propagator
also gives no sign. Edge reversal exchanges an even and an odd
derivative; the pairing is symmetric between them and the bosonic
four-dimensional propagator is invariant. The orbit of a rooted
unlabelled graph therefore has $N!/|\operatorname{Aut}(\Gamma,r)|$
labelled representatives. Its expansion factor $1/N!$ gives exactly
$1/|\operatorname{Aut}(\Gamma,r)|$.

For the classical graph, left differentiation of the complete cubic gives

$$
\partial_{\phi^A}\left(\frac16V_{BCD}\phi^B\phi^C\phi^D\right)
=\frac12V_{ABC}\phi^B\phi^C.
$$

The input derivative crosses the even cubic without a sign. With $\pi_D$
the parity of the input field $\phi^D$, the
native classical coefficient is
$(-1)^{4\pi_D}G^{AD}V_{ABC}/2=G^{AD}V_{ABC}/2$, the heat graph is
exactly $A_0Q_0$. No additional sign or symmetry factor is needed at
order zero. The complete classical equality is also replayed on every
nonzero monomial of at most three letters in the six-letter
$\mathfrak{su}_2$ odd-cotangent algebra.

## 5. The all-order coefficient and its composition law

Sections 1--4 give the unnormalized heat coefficient, with the native
ordered Wick operator already including $I_\Gamma$:

$$
Q_n^{\rm heat}
=A_0\left(\frac{A_0^4}{c_\Omega\pi^4}\right)^n
(-1)^{n(n+1)/2}
\sum_{\Gamma\in R_n^{(8)}}
\frac{\widehat Q^{(8)}_\Gamma}{|\operatorname{Aut}(\Gamma,r)|}.
$$

At $n=1$ the factor from $I_\Gamma=-K_\Gamma$ is negative. The established
positive pentagon convention therefore takes the negative of this
geometric loop factor. Dividing by it, and by the classical $A_0$, gives

$$
Q_n=
\frac{(-1)^n}{A_0}
\left(\frac{c_\Omega\pi^4}{A_0^4}\right)^nQ_n^{\rm heat}
=(-1)^{n(n-1)/2}
\sum_{\Gamma\in R_n^{(8)}}
\frac{\widehat Q^{(8)}_\Gamma}{|\operatorname{Aut}(\Gamma,r)|}.
$$

This uses only the chosen one-loop normalization, not the order-two or
order-three fitted systems. Those systems separately agree with the
result. The sequence through order twelve is

$$
(\epsilon_0,\epsilon_1,\epsilon_2,\epsilon_3,\epsilon_4,
\epsilon_5,\epsilon_6,\epsilon_7,\epsilon_8,
\epsilon_9,\epsilon_{10},\epsilon_{11},\epsilon_{12})
=(1,1,-1,-1,1,1,-1,-1,1,1,-1,-1,1).
$$

For every split $a+b=n$, not just the splits tested at low order,

$$
Q_a^{\rm heat}Q_b^{\rm heat}
=A_0^2(-1)^n\left(\frac{A_0^4}{c_\Omega\pi^4}\right)^nQ_aQ_b
=A_0\left(-\frac{A_0^4}{c_\Omega\pi^4}\right)^n
\cdot A_0Q_aQ_b.
$$

The common multiplier is independent of the split; this is the needed
$c_0c_n=c_ac_b$ identity. It is the multiplier between the heat operator
and the normalized $Q_n$, not $\epsilon_n$ alone, that obeys this law.

## 6. Relation to the heat quadratic identity

The analytic input remains [Wang, *Feynman Graph Integrals on
$\mathbb C^d$*, arXiv:2401.08113v4, Theorem 7, equation (4.8)](https://arxiv.org/pdf/2401.08113v4).
At $d=4$ its edge-shuffle sign is $(-1)^\sigma$. The same shuffle of the
odd component edge derivatives contributes $(-1)^\sigma$. These two
signs cancel. The cubic vertex words and the holomorphic four-volumes
are even. The composition factor in the definition preceding (4.8)
is also even for a rooted inner graph, since its edge number minus one
is $4b$.

The native odd diagonal vanishes on any internal cycle. For a pure
interaction collision with $k$ cubic vertices, the degree equality
$3|I|=4k-5$ requires $k\equiv2\pmod3$. The case $k=2$ is Jacobi.
Every case $k\ge5$ has
$b_1=|I|-k+1=(k-2)/3\ge1$ and hence vanishes by that odd diagonal.
Thus only the faces containing the original insertion survive.
For a component of such a rooted graph the sparsity bound is
$3|I_S|\le4|S|-5$; summing it over components after removing the root
forces one component. Removing a cycle gives zero, so the surviving
bulk is a tree with $3n+1$ vertices and $n+1$ spokes.

For the quadratic identity there are $3n+2$ cubic vertices. Choosing
the inner $3b+1$ labels gives exactly

$$
\frac1{(3n+2)!}\binom{3n+2}{3b+1}
=\frac1{(3a+1)!(3b+1)!},\qquad a+b=n.
$$

Consequently the existing heat argument yields
$\sum_{a+b=n}Q_a^{\rm heat}Q_b^{\rm heat}=0$. Section 5 now identifies
the normalized operators at every order and gives

$$\sum_{a+b=n}Q_aQ_b=0.$$

The extension to every finite word of original holomorphic currents
uses the same marked density multiplied by that full current word.
There is no change in the parity count, slot factor or heat multiplier.
The external analytic theorem and the existing face-factorization
argument are explicitly retained as derived input; the finite replay
is not presented as a direct all-order computation of the quadratic
identity.
