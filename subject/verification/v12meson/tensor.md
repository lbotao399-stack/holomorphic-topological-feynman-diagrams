# Mixed derivatives for two independent gauge factors

Use [the same relative complex](README.md). Order the two fermion pairs by factor. For factor $j$ set $A_j=\gamma_{j,+}\gamma_{j,-}$, $B_j=\beta_j^+\beta_j^-$ and write

$$
\begin{aligned}
F_j&=A_jB_j,\\
D_j&=\gamma_{j,+}\beta_j^+-\gamma_{j,-}\beta_j^-,\\
T_j&=c_j(\gamma_{j,+}\beta_j^++\gamma_{j,-}\beta_j^-).
\end{aligned}
$$

In a polynomial acting on these expressions let $x,y$ be the physical derivative waves of the scalar parts of factors one and two, respectively. On $F_j$ the corresponding wave acts on $A_j$ alone. On $D_j,T_j$ it acts on the single scalar in each summand. Let $k,\ell$ act only on $c_1,c_2$. Thus $\langle k,y\rangle T_1F_2$ means

$$
(\partial_{+\dot a}c_1)
(\gamma_{1,+}\beta_1^++\gamma_{1,-}\beta_1^-)
(\partial_+{}^{\dot a}A_2)B_2 .
$$

Every displayed use of $T_j$ differentiates its ghost. The operation $(1\leftrightarrow2)$ exchanges factors and their waves, including $x,y$.

## The cochain difference

In the product of $A_1A_2$ with $B_1B_2$ the first correction acts on all remaining scalars. At the second correction the two distinct ghost species must both occur. The two assignments cancel the factorial of the labelled vertices. Moving the second odd derivative through the first residual fermion costs one minus, cancelled by restoring factor order. The two-arm scalar coefficient after extracting $(ig)^2/(64\pi^2)^2$ is $64^2/(8^2\cdot 2^4\cdot 24)=1/6$. Therefore

$$
\begin{aligned}
(A_1A_2)\star(B_1B_2)
={}&F_1F_2
-\frac{ig\hbar}{64\pi^2}
\left[\langle k,x+y\rangle T_1 F_2+(1\leftrightarrow2)\right]\\
&+\frac{(ig)^2\hbar^2}{6(64\pi^2)^2}
\langle k,\ell+2x+2y\rangle\langle\ell,k+2x+2y\rangle T_1T_2 .
\end{aligned}
$$

The separate products have only $x$ in the first summand of the bracket, and the second-order polynomial with the same prefactor is $6\langle k,x\rangle\langle\ell,y\rangle$.

The following primitive accounts for both differences. Put

$$
f(x;\ell,y)=\frac1{12}\langle\ell,x+4y\rangle\langle\ell+2y,x\rangle .
$$

Then, as cochains,

$$
\begin{aligned}
&(A_1A_2)\star(B_1B_2)-(A_1\star B_1)(A_2\star B_2)\\
&\quad=\mathbf Q\left[
\frac{\hbar}{64\pi^2}\langle x,y\rangle D_1 F_2
+\frac{ig\hbar^2}{(64\pi^2)^2}f(x;\ell,y)D_1T_2
+(1\leftrightarrow2)\right].
\end{aligned}
$$

## Direct verification

The action of $Q_0$ on a polynomial $h(x)D_1$ is $-ig[h(x+k)-h(x)]T_1$. The bare ghost cancels between the scalar and the fermion. This gives the first-order difference immediately. The terms with one ghost of each species at second order require exactly

$$
\begin{aligned}
&f(x;\ell,y)-f(x+k;\ell,y)+(1\leftrightarrow2)\\
&=\tfrac16\langle k,\ell+2x+2y\rangle\langle\ell,k+2x+2y\rangle
-\langle k,x\rangle\langle\ell,y\rangle .
\end{aligned}
$$

Expanding $f$ and using
$\langle k,\ell\rangle\langle x,y\rangle=\langle k,x\rangle\langle\ell,y\rangle-\langle k,y\rangle\langle\ell,x\rangle$
proves the equality.

For two ghosts of the second species let $u$ be the second ghost wave. The one-loop image of $h(x)D_1$ vanishes by charge cancellation. For $Q_1$ acting on $(\partial A_2)B_2$ the undifferentiated pair of the remaining species carries its charge sign. Its wave coefficient after extracting $(ig)^2/(64\pi^2)$ is

$$
\langle\ell,u\rangle\left(y+\frac{\ell+2u}{3}\right)
\longrightarrow
\langle\ell,u\rangle\left(y+\frac{\ell+u}{2}\right).
$$

Here $y$ differentiates the remaining scalar. The first expression uses the mean head current of the second spoke. Antisymmetrizing the ghost slots gives the second. Moving $Q_1$ past $D_1$ contributes a minus. Moving $Q_0$ past $D_1$ in the higher term does the same. Their cancellation is

$$
\begin{aligned}
&\tfrac12\left[f(x;\ell,y+u)-f(x;\ell,y)
 - f(x;u,y+\ell)+f(x;u,y)\right]\\
&\qquad=-\langle\ell,u\rangle\left\langle x,y+\frac{\ell+u}{2}\right\rangle .
\end{aligned}
$$

At the remaining order $Q_1$ can act on $T_2$ and produce three identical ghosts. Let their ordered waves be $k,u,v$ within that factor. For the pair $u,v$ the contracted scalar's current is $r_1u+(1-r_2)v$. Interchanging $u,v$ turns the normalized triangle average into a square average, since $0<r_1<1-r_2<1$. Consequently the three-ghost coefficient vanishes by

$$
\sum_{\substack{(k,u,v)\\\mathrm{cyclic\ orders}}}
\langle u,v\rangle\int_0^1\!\!\int_0^1 f(x;k,su+tv)\,ds\,dt=0 .
$$

To expand the integral put $n=\langle k,x\rangle$. Its value multiplied by $36$ is

$$
\begin{aligned}
&3n^2+6n\langle k,u+v\rangle-3n\langle x,u+v\rangle\\
&\quad-8\big(\langle k,u\rangle\langle x,u\rangle
+\langle k,v\rangle\langle x,v\rangle\big)
-6\big(\langle k,u\rangle\langle x,v\rangle
+\langle k,v\rangle\langle x,u\rangle\big).
\end{aligned}
$$

The first and third terms give a common $\langle x,k+u+v\rangle$ times the cyclic sum of $\langle u,v\rangle\langle x,k\rangle$, zero by the two-dimensional determinant identity. The other terms cancel pairwise in the cyclic sum. There are no higher unary terms on these cochains. Every internal matter edge uses a scalar and a fermion, so an interior interaction would need an insertion $b$ to contract its ghost.

[Polynomial calculation](identities.py) · [log](identities.log). The three identities compare 33, 12 and three sets of 62 terms before cancellation. [Exterior-algebra calculation](tensor.py) · [log](tensor.log). The raw combined product has $1,24,132$ monomials in increasing loop order. The cochain differences have $16,132$ nonzero terms. The two coefficients of the primitive have $16,120$ terms. The three residuals vanish separately.

## Arbitrary tensor power

For decoupled gauge factors, deletion of the unary insertion leaves a connected path of interactions. Propagator colours force all its vertices into the same factor. Hence $\mathbf Q$ is the signed tensor sum. Every positive-loop product component touches both insertions. A product on disjoint factors therefore equals ordinary multiplication.

The [marked homotopy](../../foundations/bv/marked/common.md) can be used in this relative complex. Constant gauge averaging commutes with all operations. For every abelian factor a bare ghost at the insertion is a spectator, since there is no $b$ at any interaction vertex. Thus the ideal of bare ghosts is preserved by $\mathbf Q$. On neutral inputs the bare-ghost term of $Q_0$ is the total charge, hence zero. Every positive-loop ghost surviving at an interaction vertex is differentiated. In the unary path both endpoints supply a source, and in a product tree setting its sole root source to zero makes that component passive and kills its current volume. The projection onto neutral cochains followed by setting all bare ghosts to zero is consequently a chain retraction. Applying it to any absolute primitive of a relative difference makes the same difference exact in the relative complex.

Associativity and graded commutativity now permit regrouping all factors on cohomology. With the [one-factor representative](../../physics/chiral/README.md) this gives

$$
\left[\left(\prod_{j=1}^r A_j\right)\star
\left(\prod_{j=1}^r B_j\right)\right]
=\left(\frac{ig\hbar}{64\pi^2}\right)^r
\left[\prod_{j=1}^r\mathcal O_j\right].
$$

An independent check of the order and sign uses the tensor product of the [one-factor detectors](README.md). It annihilates every boundary by the tensor sum formula. In the raw combined product every positive-loop term has derivatives and no $b$, so no such term can reach a detector slot in every factor. The bare term gives

$$
(\ell_1\otimes\cdots\otimes\ell_r)
\left[\left(\prod_{j=1}^r A_j\right)\star
\left(\prod_{j=1}^r B_j\right)\right]
=\left(-\frac{ig\hbar}{64\pi^2}\right)^r.
$$

The factorization proves divisibility by $\hbar^r$. The detector excludes divisibility by $\hbar^{r+1}$ at $g\ne0$.
