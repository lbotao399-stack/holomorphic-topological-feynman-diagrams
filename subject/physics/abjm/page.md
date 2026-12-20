# Wrapped branes, ranks and a change of Page gauge

**[P+C]** A single line-bundle twist on $\mathbb{CP}^3$ gives the
rank, level and topological-charge transformations of a two-node
duality. The input is the string endpoint assignment below. This
calculation uses the curvature terms in the brane charge, keeping
[the classical period calculation](periods.md) separate.

## 1. Four probes

Let $H$ be the positive hyperplane class, $\int_{\mathbb{CP}^3}H^3=1$.
Use [AJTZ (5.22), (5.36)](https://arxiv.org/abs/1007.2451) for the
sign of $B$ and the units of the Page periods. For the probe charge
use the Wess–Zumino factor
$e^{\mathcal F}\sqrt{\widehat A(T)/\widehat A(N)}$ with
$\mathcal F$ the world-volume flux in integral units, $T,N$
the tangent and normal bundles. The Euler sequence gives
$p_1(T\mathbb{CP}^r)=(r+1)H^2$. The normal of a hyperplane has
$p_1=H^2$. Thus the wrapped D6, D4, D2 and D0 charge vectors,
including their Poincaré duals, are

$$
\begin{aligned}
 \mathrm{D6}(j)&=e^{jH}(1-H^2/12),&
 \mathrm{D4}(j+1/2)&=H e^{(j+1/2)H}(1-H^2/24),\\
 \mathrm{D2}(j)&=H^2e^{jH},&
 \mathrm{D0}&=H^3,\qquad j\in\mathbb Z .
\end{aligned}
$$

The flux on $\mathbb{CP}^2$ is half-integral by the Freed–Witten
condition. See [Aharony, Hashimoto, Hirano and Ouyang (AHHO),
§§3.3–3.4](https://arxiv.org/abs/0906.2390). The D4 is exactly
$\mathrm{D6}(j+1)-\mathrm{D6}(j)$ since
$1/8-1/24=1/12$. The next two differences give
$\mathrm{D2}(j+1)$ and $\mathrm{D0}$.

For charge vectors $v,w$ the Dirac pairing is
$\int v(-H)w(H)$, with $v(-H)$ reversing odd powers of $H$.
In particular

$$
\begin{aligned}
 \langle\mathrm{D6}(i),\mathrm{D6}(j)\rangle
 &=\frac{(j-i)^3-(j-i)}6,\\
 \langle\mathrm{D6}(i),\mathrm{D2}(j)\rangle&=j-i .
\end{aligned}
$$

Thus in order $\mathrm{D6}(0),\mathrm{D6}(1),\mathrm{D2}(1),-\mathrm{D2}(0)$ the pairing has identity upper-right block,
negative identity lower-left and zeros elsewhere. This is an
integral basis. Indeed $K^0(\mathbb{CP}^3)$ has basis the first
four powers starting at zero of $\mathcal O(1)-1$.
Under $\sqrt{\widehat A}\,\mathrm{ch}$ their images are the first
four successive differences starting with $\mathrm{D6}(0)$.
The displayed probes give these differences by integer operations
in both directions. For the charge and flux-jump law see
[Moore and Witten (2.12)–(2.17)](https://arxiv.org/abs/hep-th/9912279).
No choice of ten-dimensional self-dual flux partition function
is used here.

## 2. Fixing the Page periods by endpoints

Use ranks $N_1,N_2$ and signed levels $(k+h,-k)$, initially
$k>0$, $h\ge0$. The signed string tadpole of a probe $v$ is

$$
 \int_{\mathbb{CP}^3}
 v(H)(n_0+n_2H+n_4H^2+n_6H^3).
$$

Take the D6 probes with zero and one flux to be the two baryon
vertices with $N_1,N_2$ endpoints, respectively, and the last
two probes in the ordered basis to be the node monopoles.
This extends AHHO §3.4.3 and AJTZ §5.4 to nonzero Romans mass.
It is a physical identification. With it the equations have
a unique solution,

$$
\begin{aligned}
 N_1&=n_6-n_2/12,&
 N_2&=n_6+n_4+5n_2/12+n_0/12,\\
 k+h&=n_2+n_0,&-k&=-n_2.
\end{aligned}
$$

$$
 \boxed{n_0=h,\quad n_2=k,\quad
 n_4=N_2-N_1-k/2-h/12,\quad n_6=N_1+k/12.}
$$

Equivalently the periods are the sum of $h$ fluxless D8 wall
charges, $k$ D6 walls on $\mathbb{CP}^2$ with flux $-1/2$,
$N_2-N_1$ fluxless D4 walls on $\mathbb{CP}^1$, and $N_1$ D2
walls. The D8 term contributes $-h/12$ to $n_4$. The D6 walls
contribute $k(1/8-1/24)$ to $n_6$. These are shifted periods in
the probe frame. AJTZ (5.35) uses an unshifted dictionary.

For $h=0$ put $d=N_2-N_1$ and $b_0=1/2-d/k$. Then

$$
 n_4+b_0k=0,\qquad
 n_6+b_0n_4+b_0^2 k/2
 =N_1+\frac{d(k-d)}{2k}-\frac{k}{24}.
$$

This recovers the Page and induced-charge terms of AHHO
(3.23)–(3.28). The additional bulk $1/(24k)$ in (3.26) is
outside this brane calculation.

## 3. The same transformation on both sides

The endpoint number of $\mathrm{D6}(j)$ is

$$
\begin{aligned}
 Q(j)&=n_6+j n_4+(j^2/2-1/12)n_2+(j^3/6-j/12)n_0\\
 &=N_1+jd+\frac{j(j-1)}2k+\frac{j^3-j}6h,\\
 Q(j+1)-2Q(j)+Q(j-1)&=k+jh .
\end{aligned}
$$

A change $B\mapsto B-H$ in these units multiplies the Page vector
by $e^H$. Equivalently, keep the vector fixed and multiply the
four probes by $e^H$. The two descriptions give identical string
numbers. The key identity is

$$
 \mathrm{D6}(2)=2\mathrm{D6}(1)-\mathrm{D6}(0)+\mathrm{D2}(1).
$$

Consequently the next pair of ranks is $Q(1),Q(2)$, and the
next levels are fixed by the second differences,

$$
 (N_1,N_2;k+h,-k)\longmapsto
 (N_2,\,2N_2-N_1+k+h;\ k+2h,-k-h).
$$

On the field side the first node sees $2N_2$ flavours.
[Kapustin, Willett and Yaakov §4.4](https://arxiv.org/abs/1012.4021)
give the two-node sphere-integral transformation. The new rank is
$2N_2+|k+h|-N_1$. The background quadratic phase shifts the
spectator level by $2(k+h)$ before exchanging nodes.
At trial scalar charge $1/2$ the matter determinant is the same
for the conifold quartic. Its four mesons have a nondegenerate
quadratic superpotential, so integrating them out restores the
quartic. See also [Benini, Closset and Cremonesi §4.1](https://arxiv.org/abs/1108.5373).
This tests the duality data where the ranks exist and the dualized
level is positive. Continuing a polynomial past a zero level does
not implement Aharony duality.

For topological charges $T_1,T_2$ the electric brane vector is

$$
 T_1\mathrm{D2}(1)-T_2\mathrm{D2}(0)
 =(T_1-T_2)H^2+T_1 H^3 .
$$

Express it in the twisted probe basis and obtain
$(T_1',T_2')=(T_2,2T_2-T_1)$. The signed tadpole
$(k+h)T_1-kT_2$ is unchanged. The Fayet–Iliopoulos couplings
transform to $(2\eta_1+\eta_2,-\eta_1)$ after exchanging nodes,
in agreement with $\eta_1 T_1+\eta_2 T_2=\eta_1'T_1'+\eta_2'T_2'$.

A further check uses the spin Chern–Simons form on cocharacters.
Bifundamentals screen relative Wilson charge. Integral monopoles
screen multiples of $k+h$ and $k$ in the diagonal charge, so the
remaining electric one-form symmetry has order $\gcd(k,h)$.
For its order-$t$ subgroup the common fractional cocharacter
has every entry $1/t$. Pairing with each integral unit requires
$t\mid k,h$. Its self-pairing is

$$
 \frac{(k+h)N_1-kN_2}{t^2}.
$$

Integrality is the spin condition for the enlarged lattice with
this trace form. The bifundamental weights vanish on this common
shift. The numerator changes by $-(k+h)^2$, divisible by $t^2$.
This checks the obstruction to gauging the subgroup, with no
assumption that a scalar can dress the fractional monopole.
For the distinction between endpoints and local scalars see
[the one-form anomaly calculation in §2.2](https://arxiv.org/abs/2608.30349).

## 4. Moving the light particle to a node of level zero

Take $h>0$ and $k=h\ell$, $\ell$ a positive integer. In the
charged sector $(T_1,T_2)=(\ell m,(\ell+1)m)$ the brane vector
is $-m\,\mathrm{D2}(-\ell)$. Its world-volume degree is precisely
the one in [the central curvature equation](massive.md). The
inverse twist repeated $\ell$ times takes it to charges $(0,m)$.
The Page periods and gauge data in this frame are

$$
\begin{aligned}
 D&=N_1-N_2+\frac{h\ell(\ell+1)}2,\qquad
 Q(-\ell)-Q(1-\ell)=D,\\
 (n_0',n_2',n_4',n_6')&=(h,0,-D-h/12,Q(-\ell)),\\
 (N_1',N_2';k_1',k_2')&=(Q(-\ell),Q(1-\ell);h,0).
\end{aligned}
$$

Here $D$ is the coefficient in [the scalar sum](flux.md).
In the last frame put flux $m\ne0$ on one colour of the
second node and zero everywhere else. There is no electric
dressing. For positive ranks its bare trial charge is

$$
 |m|Q(-\ell)-|m|\big(Q(1-\ell)-1\big)
 =|m|(D+1).
$$

This is the dressed charge in the original frame whenever the
rectangle fits. This equality compares two configurations.
It requires no assumption that all scalar sectors map flux by
flux. Dualizing the zero-level node itself would involve extra
monopole singlets.

The two [gravity invariants](periods.md) now reduce to

$$
\begin{aligned}
 n_2^2-2n_0 n_4&=2hD+h^2/6,\\
 n_2^3-3n_0 n_2 n_4+3n_0^2 n_6&=3h^2 Q(-\ell).
\end{aligned}
$$

For $D\ge0$ the smooth branch in the given orientation therefore
exists at the level of these period equations precisely for

$$
 Q(-\ell)>\frac{(2D+h/6)^{3/2}}{3\sqrt h}.
$$

Indeed the second invariant must be positive and its square
must exceed the cube of the first. The wrapped
$\mathrm{D4}(1/2-\ell)$ has tadpole $-D$ by the first
difference of $Q$. Thus the two independent numbers are a
D6 endpoint number and a D4 endpoint number in the same frame.

Replacing the periods in the [classical wrapped mass](geometry.md)
gives $D+h/12$ per brane in AdS units, while the unit-charge scalar gives $D+1$.
The difference $1-h/12$ is what remains after the charge shifts
alone. Neither a quantum brane energy nor a subleading bulk
spectrum follows from the classical action.

For example, ranks $(7,9)$ and levels $(6,-4)$ give ranks
$(9,7)$ at $(4,-2)$ and $(13,9)$ at $(2,0)$. The charge pairs
$(2,3),(1,2),(0,1)$ give respectively
$6-2+1=5$, $2+2+1=5$, $13-8=5$. Both period invariants are
constant, $50/3$ and $156$.

Run `python subject/physics/abjm/page.py` for the
[symbolic identities](page.py) and [checks](page.log).
