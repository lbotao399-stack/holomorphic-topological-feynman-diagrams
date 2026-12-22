# A supported lift across the unmixed rank-two orbit on the action page

Use the [unmixed frame and support $Y'$](../CROSSING.md) and [angular comparison](ANGULAR.md). Fix $d=17$, $h=b+j=2$, $M=9$ and principal weight $25$. On the page obtained by taking Koszul homology and then cohomology of the induced action **including transport**, restriction on supports from $Y'$ to the mixed orbit $Y$ has rank **one**. Its target is one-dimensional by [TRANSPORT](../TRANSPORT.md). The construction below gives a preimage of the [discriminant generator](README.md).

This concerns the action page. On the mixed orbit the [higher arrow calculation](../TRANSFER.md) is available. On $Y'$ outgoing higher differentials may still obstruct the lift. A determination of the image of restriction on the final supported groups needs those differentials.

## The coefficient correction

Start in the adapted coordinates of [CROSSING](../CROSSING.md#the-action-at-zero-angular-coefficient). Set angular coefficients to zero. Keep the four doublets in the order $A_1,A_2,C_1,C_2$ and use the remaining two slots in the order $H_{0,1},U$, with alternating extension. The vertical Hamiltonian $U$ enters only through its pure cubic $U_3$. Every term includes $1/(abc)$, so multiplication by any quadratic coefficient gives zero. Write the required parts of the potential as

$$
 H=zL+Q+P+zG+W+\cdots,\qquad
 L=l_y y+l_t t,\quad Q=ay^2+byt+ct^2 .
$$

Here $P$ and $W$ are the pure cubic and quartic, respectively, and $G$ is the quadratic multiplying $z$. For the two symmetric constant form slots use

$$
 \alpha=dy\wedge dt,\qquad
 \beta_y=dz\wedge dy,\quad \beta_t=dz\wedge dt.
$$

Use no translation slots. Thus the transport differential on this cochain is zero. Terms with one or two $\beta$ factors compensate the variation of $\alpha$ under the linear vertical shears. They have zero metric projection.

For the invariant calculation the two components of $\beta$ are encoded in the binary linear form $\beta_t y-\beta_y t$. In the table, a shape $(n,r,l,a')$ specifies the multiplicities of the factors

$$
 P^{n},\ U_3,\ (\beta_t y-\beta_y t)^r,\ L^l,\ G^{a'},\ W^l,
 \qquad \alpha^{2-r}.
$$

Here the first six expressions specify tensor inputs to binary contractions. The last is an ordinary symmetric factor. Each shape has $n=7-r-l$, $a'=r-l$. Replacing $P$ by $G$ or two copies of $P$ by $LW$ changes $(X,Z)$ by $(-1,1)$ while preserving $M$. Each replacement is matched by changing one $\alpha$ to a $\beta$, which carries $(1,-1)$. The leading term at $r=0$ is

$$
 -\frac{1}{8abc}\,d(\operatorname{Disc}^2)_P[U_3]\,\alpha^2 .
$$

The four doublets contribute $(0,-4)$, the horizontal ghost $(2,-2)$, the cubic ghost $(1,1)$, the seven cubics $(7,21)$ and the poles $(0,-6)$. This gives $(10,10)$, with $M=1+1+7=9$.

The contractions are $SL_2(w)$ invariant. For the simultaneous reflection of $x^1,t$, the four doublets contribute sign $+1$. The binary inputs have total degree $3n+3+r+l+2a'+4l=24$, so the twelve determinant contractions together have even sign. There is one extra determinant sign on the Hamiltonian, one on the Laurent root, and two altogether on the $\alpha$ and encoded $\beta$ factors. These signs multiply to one. The $x$ rotations preserve the doublet volume. The expressions are therefore relative invariant cochains.

## The action equations before solving

The angular insertions $z^p H^{q+1}$ with $p+2q\ge1$ have no pure cubic at $z=0$. This gives the Koszul cycle condition. With all four doublets present only their scalar adjoint trace can enter the action on this exterior line. It vanishes by the [doublet calculation](../CROSSING.md#the-action-at-zero-angular-coefficient). Terms requiring more than four doublets vanish. The bracket of two positive horizontal ghosts cannot produce the cost-one horizontal generator. The extra horizontal component of a mixed bracket contains $c_U(z)$ of order at least two in $z$, and the vertical component $z^p H^q\partial_z U$ can supply a pure cubic only for $H_{0,1}$, whose ghost is already present. At $z=0$ two vertical Hamiltonians of degree at least three bracket to degree at least four. Hence the ghost factors themselves add no further scalar equations.

For a horizontal Hamiltonian the variation of the potential is $-\partial_z(z^p H^{q+1}/(q+1))$ at fixed $y,t$. At $p\ge2$ only $p=2$ could affect the displayed coefficients, giving a multiple of $Q$ or a term of higher degree. At $p=1$ one has $q\ge1$ and the pure quartic contribution is divisible by the quadratic coefficients. The terms linear in $z$ have $w$ degree at least three. At $p=0$ the case $q=1$ is already exterior, and $q\ge2$ cannot contribute modulo the quadratics. These horizontal fields have no linear part on the constant forms.

Only the linear shears $U=zy,zt$ and the pure cubic Hamiltonians remain. Indeed the parameter variation is $-U_t H_y+U_y H_t+c_U(z)$, where the last term is independent of $w$. On the Laurent root, the pure cubic $P$ and $L$ are fixed. The nonzero variations are

$$
\begin{array}{c|ccc}
 U & \delta G & \delta W & \mathcal L_{X_U}\alpha\\ \hline
 zy & P_t & 0 & \beta_y\\
 zt & -P_y & 0 & \beta_t\\
 y^{3-j}t^j & -j y^{3-j}t^{j-1}l_y+(3-j)y^{2-j}t^j l_t
 & -j y^{3-j}t^{j-1}P_y+(3-j)y^{2-j}t^j P_t & 0
\end{array}
$$

Omit terms with zero coefficients. All $\beta$ factors are fixed. For $P_v$ the coefficient of $y^{3-v}t^v$, the $W$ variation in the last row has coefficient $3(v-j)P_v$ at exponent $j+v-1$. In the first two rows the $G$ variation at exponent $i$ equals $(i+1)P_{i+1}$ and $(i-3)P_i$, respectively. The full remaining differential applies these variations to each factor and antisymmetrizes the varying generator against the $U_3$ slot.

## A rational certificate

The script builds polynomials with the contraction of order $r$ on binary forms $f,g$ given by

$$
 \sum_{u=0}^r(-1)^u\binom{r}{u}
 (\partial_y^{r-u}\partial_t^u f)
 (\partial_y^u\partial_t^{r-u}g).
$$

This contracts by the alternating tensor, so every step is equivariant. Apply successively in the input order above, retaining outputs whose degree can still reach zero. To keep the generating set small, at each step select independent outputs of each degree at $P=y^3+t^3$ in enumeration order. Record the full contraction path for each selected polynomial. There is no requirement that these give all invariants.

| Shape | Selected columns |
|---|---:|
| $(5,2,0,2)$ | 11 |
| $(4,2,1,1)$ | 45 |
| $(3,2,2,0)$ | 41 |
| $(6,1,0,1)$ | 4 |
| $(5,1,1,0)$ | 12 |
| $(7,0,0,0)$ | 1 |

At this cubic the 114 differential columns have rank 85. Reduce the last column against the preceding ones, retaining the changes of basis. Its remainder is zero. The leading coefficient on $U_3=y^3$ must be $-729/2$ since $\operatorname{Disc}(y^3+t^3)=-27$ and its derivative in that direction is $-54$. Scale the relation accordingly.

The verification then **removes the specialization**. The routine `build()` evaluates all 84 selected paths in this relation with the four cubic coefficients as independent indeterminates. It returns a dictionary of 3474 rational monomial coefficients. The script checks the 40 leading monomials against the derivative of the expanded discriminant square. It also applies every term of the variation table to the generic polynomial and checks that every coefficient of the alternating differential vanishes over the rationals. No orbit-density or modular rank assumption enters this last check.

Run `python3 -IB crossing.py | cmp - crossing.log` with Python 3.9 or later. The labels of the monomial dictionary are documented in the script.

## Restriction

By the [angular support test](ANGULAR.md), this cycle lifts to a class with support in $u$ on Koszul homology and the induced action of that lift is zero there. Restrict to $l=(1,0)$ and the [mixed scalar lifts](../SLICE.md#the-scalar-lifts). Evaluate the doublet volume, take $E$ in the last slot and apply the metric pairing. The Hamiltonian of $E$ is $-H$, so $U_3=-P$. The leading contraction is

$$
 -\frac18\,d(\operatorname{Disc}^2)_P[-P]
 =\frac18\left.\frac{d}{ds}\right|_{s=0}
    (1+s)^8\operatorname{Disc}(P)^2
 =\operatorname{Disc}(P)^2 .
$$

All remaining terms contain a $dz$ and have zero pairing. The scalar $H_{0,1}$ row is unchanged since the two lifts have the same horizontal $z$ component, and the $S$ row is zero. The [detector](README.md#extracting-the-coordinate) gives one. Thus the supported action class is nonzero and the restriction has rank one.
