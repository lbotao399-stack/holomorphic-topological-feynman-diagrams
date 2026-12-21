# A genuine common trace on the negative diagonals

For a finite-dimensional $E_8$ module $V$ and a fundamental degree $m$, let $I_m(V)$ be the coefficient of $\operatorname{Tr}_{248}X^m$ in $\operatorname{Tr}_V X^m$ modulo products of positive-degree invariant polynomials. The adjoint traces in degrees $2,8,12,14,18,20,24,30$ are basic by the [Cartan Jacobian test](README.md#nonzero-integrated-disks). Thus $I_m(248)=1$. The least dimension of a genuine nontrivial module satisfying $I_8=0$ is
$$
 \boxed{8091=3875+17\cdot248.}
$$
This allows direct sums with nonnegative multiplicities. It makes no irreducibility assumption. Use this trace for the [negative diagonals](README.md#criterion-for-all-ordered-trace-disks) with the ordinary primary couplings kept fixed. The [charge series](series.md) provides an independent measurement of the coefficients.

## Character and primitive coefficients

In [Bourbaki coordinates](../octic/colour.md#root-evaluation) the first and last fundamental weights are $2e_8$ and $\theta=e_7+e_8$, the highest root. The half-sum of positive roots is $\rho=(0,1,2,3,4,5,6,23)$. With fundamental weights $\omega_j$, the Weyl formula gives
$$
 \dim V_{\lambda}=
 \prod_{\substack{\alpha>0\\ E_8\ \mathrm{roots}}}
 \frac{(\lambda+\rho,\alpha)}{(\rho,\alpha)},\qquad
 (\dim V_{\omega_j})_{j=1}^8=
 (3875,147250,6696000,6899079264,146325270,2450240,30380,248).
$$
The orbit of $2e_8$ has $2160$ elements and multiplicity one in $V_{\omega_1}$. Any other dominant weight in it has smaller squared norm, since its difference from the highest weight is a negative sum of simple roots and their pairing with both dominant weights is nonnegative, with strict decrease of squared norm for distinct weights. The $E_8$ lattice is even. Only roots and zero remain. In Freudenthal's formula at $\theta$, the only possible strictly higher weights $\theta+j\alpha$ have $j=1$ and $(\theta,\alpha)=0$. There are $63$ such positive roots. The root and zero multiplicities are
$$
 \frac{2\cdot63\cdot2}{(2e_8,2e_8+2\rho)-(\theta,\theta+2\rho)}
 =\frac{252}{96-60}=7,\qquad 3875-2160-7\cdot240=35 .
$$

For a regular Cartan point take the Jacobian with rows $\nabla\operatorname{Tr}_{248}X^m$. Replace row $m$ by $\nabla\operatorname{Tr}_V X^m$ and divide the resulting determinant by the original. Every decomposable term differentiates into a combination of lower rows. Thus the ratio is exactly $I_m(V)$. The [integer replay](trace.py) uses two regular Cartan points, generates both Weyl orbits by simple reflections and uses fraction-free determinant elimination.

| Degree | Orbit of $2e_8$ | $3875$ | $3875\oplus17\cdot248$ |
|---:|---:|---:|---:|
| 2 | 18 | 25 | 42 |
| 8 | $-24$ | $-17$ | 0 |
| 12 | 216 | 223 | 240 |
| 14 | $-528$ | $-521$ | $-504$ |
| 18 | $-288$ | $-281$ | $-264$ |
| 20 | $719736/41$ | $720023/41$ | $720720/41$ |
| 24 | $-8540136/199$ | $-8538743/199$ | $-8535360/199$ |
| 30 | $107369712/61$ | $107370139/61$ | $107371176/61$ |

The full octic survives. With $a=\operatorname{Tr}_{248}X^2/60$, evaluating along $\theta$ where $a=2$ gives
$$
 (\operatorname{Tr}_{8091}X^2,\operatorname{Tr}_{8091}X^4,
   \operatorname{Tr}_{8091}X^6,\operatorname{Tr}_{8091}X^8)
 =(2520a,2160a^2,2880a^3,5040a^4).
$$
Only the octic primitive vanishes among the fundamental degrees. Above degree thirty every homogeneous trace is decomposable.

## Minimality and two factors

The Weyl formula is increasing in each dominant label. Among weights supported on nodes $1,7,8$ the only sum of two fundamental weights with dimension at most $119722$ is $2\omega_8$ of dimension $27000$. The weight $3\omega_8$ has dimension $1763125$. Hence below $8091$ the only nontrivial possibilities are $248$ and $3875$. One copy of $3875$ forces $17$ adjoints. Both modules are real orthogonal, since $3875$ occurs once in the symmetric square of the real adjoint. A nontrivial representation of compact $E_8$ is faithful by simplicity and trivial center.

On $E_8\times E_8$ each primitive coefficient must vanish separately. A tensor product $V\boxtimes W$ contributes
$$
 \big((\dim W)I_8(V),(\dim V)I_8(W)\big).
$$
The cross terms are products. Any irreducible summand carrying both actions costs at least $248^2=61504$. Thus the faithful minimum is $16182$, the sum of one $8091$ on each separate factor.

If at least one summand must carry both actions, the minimum increases to $181226$. One $(248,248)$ plus $15$ copies of $3875$ and $7$ adjoints on each separate side works, since $248-15\cdot17+7=0$. Within that bound the only possible mixed irreducible is $(248,248)$. The remaining dimension is at most $119722$. The two further single-factor possibilities have
$$
 I_8(27000)=248+2^7+17=393,\qquad
 I_8(30380)=248-2^7-1=119.
$$
Indeed $\operatorname{Sym}^2(248)=1+3875+27000$ and $\Lambda^2(248)=248+30380$, from the highest weights $2\theta$ and $2\theta-\alpha_8$, the invariant metric, the bracket and dimensions. The symmetric and exterior square characters are $(\chi(X)^2\pm\chi(2X))/2$ in exponential coordinates. Thus at least $15$ copies of $3875$ are needed per side even with just one mixed summand. A second mixed summand or either larger single-factor representation then exceeds the bound.

If every irreducible summand must carry both actions, the minimum is $16052544$. The [exact enumeration](trace.log) checks this extra constraint. To see it directly, every individual factor must have dimension at most $16052544/248=64728$. Besides the three products built from $248,3875$, only products of $248$ with $27000$ or $30380$ can occur, allowing both orientations. These last products have combined index at least $59892$, while each $(248,3875)$ or reversed product contributes $-341$ and at most sixteen fit. A $(3875,3875)$ consumes $15015625$ and leaves insufficient dimension to cancel its index $-65875$ on each side. With these excluded, equality of the two indices forces equal multiplicities $b$ of the two orientations of $(248,3875)$. The multiplicity $c$ of $(248,248)$ obeys $248c=341b$. The least positive solution is $c=11,b=8$.
