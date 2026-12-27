# Recovering the M2 orientations and Hamiltonian from the line relations

Use the [rank-one M2 algebra](comparison.md#which-algebra) with
$\epsilon_1+\epsilon_2+\epsilon_3=0$,
$\sigma_2=\epsilon_1^2+\epsilon_1\epsilon_2+\epsilon_2^2$ and
$\sigma_3=\epsilon_1\epsilon_2\epsilon_3\ne0$.
Work on a finite-dimensional complex coordinate chart. Suppose the
longitudinal modes $t_{0,n}$ act on scalar meromorphic functions by
multiplication and $H=t_{2,0}$ by a finite-order meromorphic differential
operator. No particle positions, kinetic symbol, pole order, potential
or charge are prescribed.

**Locally at a generic point** there are independent coordinates
$z_1,\ldots,z_N$ and constants $h_i\in\{\epsilon_1,\epsilon_2,\epsilon_3\}$
such that
$$
 \boxed{\begin{aligned}
 t_{0,n}&=\sum_{\substack{i\\\mathrm{positions}}}\frac{z_i^n}{h_i},\\
 H&=\sum_{\substack{i\\\mathrm{positions}}} h_i\nabla_i^2+
       \sum_{\substack{i<j\\\mathrm{pairs}}}
           \frac{2\sigma_3}{h_i h_j(z_i-z_j)^2},\\
 \nabla_i&=\frac{[H,z_i]}{2h_i},\qquad
 [\nabla_i,z_j]=\delta_{ij},\qquad [\nabla_i,\nabla_j]=0 .
 \end{aligned}}                                                    \tag{1}
$$
Here the indices label branes and $\delta_{ij}$ is one for identical
labels, zero otherwise. If the positions exhaust the chart, one local
scalar conjugation gives $\nabla_i=\partial_{z_i}$. With further coordinates
$\nabla_i-\partial_{z_i}$ may be differential in those coordinates.
The empty family has all modes zero.

Thus the charge is $n_1/\epsilon_1+n_2/\epsilon_2+n_3/\epsilon_3$,
where $n_i$ counts the corresponding positions. Equal roots need no
distinction. For two different orientations the inverse-square
coefficient is twice the remaining parameter. [Gaiotto and Rapčák,
(2.11), (2.15), (2.16)](https://arxiv.org/pdf/2012.04118v1#page=19)
give these representations. The converse here uses just the
low transverse relations. It applies on regular charts, without a
classification of modules supported at collisions or of global monodromy.

## The diagram that detects a multiple root

For polynomials $f$ in the longitudinal variable $y$ write
$\mu[f]=t(f(y))$ and $D_f=t(xf(y))$ with transverse variable $x$.
The [two-ghost relation](interval_all.md) gives the following tests.
In folded cycle number $h\ge1$, the number of transverse powers is at
least $3h+2-L\ge2h+1$ for $L$ line probes. At total transverse
degree at most two the Poisson term alone remains,
$$
 [H,\mu[f]]=2D_{f'},\qquad
 [D_f,\mu[g]]=\mu[fg'],\qquad
 [D_f,D_g]=D_{fg'-f'g}.
$$
At transverse degree three the [bulk cubic](triality.md) contributes
$3!\sigma_2/24$. Only the two-probe [ordered triangle](comparison.md#exact-first-nonlinear-term)
can enter from the line. In the commutator its sign is positive. On
$f(y)=y^d$ let $k=d-3-j$. For the ordered assignment of $j,k$ to the two outputs the integral is
$$
 \frac{3!d!}{j!k!}
 \int_0^1 \frac{v^{j+2}(1-v)^{k+1}}2\,dv
 =\frac{3(j+1)(j+2)(k+1)}{d+1}.
$$
The longitudinal outputs commute. Averaging the two assignments gives
$$
 \frac{3(j+1)(k+1)}{2(d+1)}
 \big((j+2)+(k+2)\big)=\frac32(j+1)(k+1).
$$

Equivalently, using $[H,D_f]=2t(x^2 f'(y))$,
$$
 \begin{aligned}
 [t_{3,0},\mu[f]]
  &=\frac32[H,D_f]+\frac{\sigma_2}4\mu[f''']\\
  &\quad+\frac{3\sigma_3}2(\mu\otimes\mu)
       \left(\partial_u\partial_v\frac{f(u)-f(v)}{u-v}\right).
 \end{aligned}                                                     \tag{2}
$$
These are the polynomial relations before projecting line words. They
also follow from the [defining recursion](comparison.md). The use of
the heat identity identifies the diagram in (2).

## Finite support without assuming positions

Choose a maximal set of functionally independent moments $\mu[y^n]$
as local coordinates, called active coordinates below. The remaining
coordinates are held fixed in their partial derivatives. All moments
depend only on the active coordinates. For any $f,g$,
$$
 [[H,\mu[f]],\mu[g]]=2\mu[f'g'] .
$$
Write the differential operator with active derivatives on the right.
The other derivatives commute with all active functions. Taking two
commutators with the coordinate multipliers shows that $H$ has active
order at most two and its second-order coefficients are scalar functions
of the active coordinates alone. In particular $D_f$ acts by commutator
on the active functions as a vector field $X_f$ satisfying
$X_f\mu[g]=\mu[fg']$. These statements do not bound the order in the
remaining coordinates.

Over the field of meromorphic germs the Hankel matrix of entries
$\mu[y^{i+j}]$, $i,j\ge0$, has rank at most the number of active
coordinates. Indeed its $i$th row consists of the derivatives by
$X_{y^i}$ of $\mu[y^{j+1}]/(j+1)$. Its kernel on finite polynomials
is the ideal of polynomials $P$ with $\mu[P g]=0$ for every $g$,
where the moment functional is extended linearly over the field.
The quotient has the finite dimension of the rank. Take the monic
generator of the ideal and locally order its distinct roots $z_i$
away from changes of multiplicity. The dual of the polynomial quotient
gives
$$
 \mu[f]=\sum_{\substack{i\\\mathrm{distinct\ roots}}}
        \sum_{\substack{0\le j<m_i\\\mathrm{Taylor\ orders}}}
            w_{ij} f^{(j)}(z_i),\qquad w_{i,m_i-1}\ne0 .
$$
Here $m_i$ is the multiplicity of that root. A vanishing top
coefficient would lower the degree of the annihilator. All roots
and weights are local functions of finitely many moments by solving
the recurrence and the interpolation equations. If the rank is zero
then $\mu=0$, $D_y=0$, and $[H,D_y]=2H$ gives $H=0$.

In the active derivatives, $t_{3,0}=\operatorname{ad}_H^3\mu[y^3]/48$
has order at most three. Indeed commutation with $H$ increases order
by at most one here and preserves a scalar highest symbol depending
only on the active coordinates. In this argument the highest symbol
at step $k$ is taken in degree $k$, even if it vanishes. For $G'=f$
one has $[H,D_f]=\operatorname{ad}_H^2\mu[G]/2$, which differentiates
the multiplier at most four times. At a root of multiplicity $m$
these terms and $\mu[f''']$ therefore involve at most $f^{(m+2)}$.
The triangle with two different roots involves at most $f^{(m)}$
at this root. Its diagonal contribution inside $\mu\otimes\mu$ has
highest term
$$
    w_{i,m-1}^2\frac{(m!)^2}{(2m+1)!}\,f^{(2m+1)}(z_i).
$$
This follows by expanding the divided difference in $u-z_i,v-z_i$.
For $m>1$ the inequality $2m+1>m+2$ contradicts (2) by polynomial
interpolation. All roots are simple. Throughout the argument choose
test polynomials with constant coefficients at the point of evaluation,
so differentiation never acts on the test data.

## The three possible weights

Write $w_i=w_{i0}$. The values and first derivatives of $g$ at distinct
points can be set independently. Thus
$$
 X_f z_i=f(z_i),\qquad X_f w_i=0 .
$$
The positions are independent and the positions together with a maximal
independent subset of weights are active coordinates. In these
coordinates the second-order part of $H$ is
$\sum_{\mathrm{positions}\ i} h_i\partial_{z_i}^2$ with $h_i=1/w_i$.
Indeed the double commutator above gives the bilinear form with
values $\mu[f'g']$ on the differentials of $\mu[f],\mu[g]$, which
span. The weights may still vary at this step.

The cubic active symbol of $t_{3,0}$ is
$\sum_{\mathrm{positions}\ i} h_i^2\partial_{z_i}^3$ because the
$z_i$ derivatives annihilate the weights. Take the coefficient of
$f'''(z_i)$ in (2). The left side contributes $w_i h_i^2$.
In $3\operatorname{ad}_H^2\mu[G]/4$ only the two kinetic operators
both acting on $G(z_i)$ can contribute. The diagonal divided difference
has coefficient $1/6$. Thus
$$
 h_i=\frac34 h_i+\frac{\sigma_2}{4h_i}
      +\frac{\sigma_3}{4h_i^2},\qquad
 (h_i-\epsilon_1)(h_i-\epsilon_2)(h_i-\epsilon_3)=0.
$$
Each $h_i$ is locally constant. In particular the active coordinates
are now exactly the $N$ positions. This argument retains the
diagonal triangle even when the total charge vanishes.

## Flatness and the potential

With $\nabla_i$ as in (1), the double commutator gives
$[\nabla_i,z_j]=\delta_{ij}$. Thus
$V=H-\sum_{\mathrm{positions}\ i}h_i\nabla_i^2$ commutes with the
positions. It can still act on the other coordinates. The first two
commutators give
$$
 D_f=\sum_{\substack{i\\\mathrm{positions}}}
             \left(f(z_i)\nabla_i+\tfrac12 f'(z_i)\right),
 \qquad
 0=[D_f,D_g]-D_{fg'-f'g}
   =\sum_{\substack{i,j\\\mathrm{ordered\ positions}}}
              f(z_i)g(z_j)[\nabla_i,\nabla_j].
$$
Interpolation gives flatness. Take $f$ with first three derivatives
zero at every position, keeping the values arbitrary. The left side
of (2) is zero. In the first term on the right only
$-3\sum_{\mathrm{positions}\ i} f(z_i)[\nabla_i,V]/2$ remains.
Off the diagonal use
$$
 \partial_u\partial_v\frac{f(u)-f(v)}{u-v}
 =\frac{f'(u)+f'(v)}{(u-v)^2}
  -\frac{2(f(u)-f(v))}{(u-v)^3}.
$$
It follows that
$$
 [\nabla_i,V]=-4\sigma_3
     \sum_{\substack{j\ne i\\\mathrm{other\ positions}}}
     \frac1{h_i h_j(z_i-z_j)^3}.
$$
Finally $[H,D_y]=2H$ gives
$2V=-\sum_{\mathrm{positions}\ i}z_i[\nabla_i,V]$.
This proves (1), including any position-independent term. If there
are no further coordinates, each $\nabla_i-\partial_{z_i}$ is
multiplication by a function and flatness gives a local primitive
on a simply connected regular chart. Conjugation by its exponential
removes all those functions. Conversely the known Calogero formulas
remain valid with commuting $\nabla_i$ satisfying (1), by substitution
in the differential operator relations.

The same mixed coefficient follows directly from the
[one-vertex separated heat integral](../../../../line-defects/m2-fusion/separated.md#raising-the-transverse-degree).
At rank one divide the physical letter by $e$, with
$e^2=-\epsilon_2\epsilon_3$. The two probes give
$-2\epsilon_1 e^2/(h_i h_j)=2\sigma_3/(h_i h_j)$.
This calculation constrains the representation of the line algebra.
It keeps the eleven-dimensional couplings fixed.

## Checks

The [replay](m2_rigidity.py) checks the two triangle extractions,
confluent weights, cubic symbols and the role of the inverse-square
interaction. The [tests](m2_rigidity.log) include a stack of total charge zero. Removing the potential gives ten nonzero residuals on the mixed triple. The two orientations of each split are checked separately before averaging.

~~~sh
python3 -IB m2_rigidity.py | cmp - m2_rigidity.log
~~~
