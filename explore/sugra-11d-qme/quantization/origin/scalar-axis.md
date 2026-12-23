# Two coupled scalar coefficients on the vertical axis

Use the [scalar restriction](scalar-multiplicity.md) of a global supported class at $T=2k-3$, $k\ge7$. Suppose its first nonzero normal index is $R=2$. Then
$$
                              T\ge39.
$$
This improves the earlier bound $T\ge33$. The condition concerns the kernel of the index-one restriction.

## Keep the horizontal difference field

In the [axis coordinates](vertical.md#the-axis-and-two-horizontal-variables) use **all** $D_{ij},C_{ij}$ at once. They are the divergence-free fields
$$
 D_{ij}=(j+1)t^iu^j\partial_t-\tfrac i2t^{i-1}u^j
 (y^2\partial_2+y^3\partial_3),\qquad
 C_{ij}=t^iu^j(y^2\partial_2-y^3\partial_3),
 \qquad t=y^1,\quad u=y^2y^3.
$$
Here $i,j\ge0$ are monomial labels. Use $X$ for the odd vector and $Y$ for the even vector representing the normal two-form. In $Y$ let $a,\mu$ be the coefficients of $D_{00},C_{00}$ respectively. Work at invertible $\mu$ and expand at zero vertical eigenvalue $\lambda$ of the linear field $\lambda D_{10}+\mu C_{00}$. The two horizontal shifts still give the two horizontal support coordinates times units. Taking their residues leaves support at $a=0$ and the differential
$$
                         dX=-[X,X]/2,\qquad dY=-[X,Y].
$$
Project to the planar and ambient frame coefficients first. For scalar count $h=0$ there is one exterior slot after the two residues, since the initial vector count including the support shift is six. The three support shifts and the two removed translation slots account for five.

Let $n$ be the total number of $C$ fields including odd ones and the signed power of $\mu$. The signed number of even $D$ fields minus the number of odd $C$ fields is $s=T-2R-n$. Including the negative exponent of $a$, the label sums on a word are
$$
  \sum_{\text{field slots}}j=R,\qquad
  \sum_{\text{field slots}}i=R+s+1 .
$$
These follow from the Taylor and $D_{10}$ weights. The brackets preserve $n$. Count a $C$ as active unless it is the even $\mu$. Since $C_{00}$ is central, a bracket splitting cannot introduce an even $\mu$. Splitting $\mu$ introduces an active $C$. Thus keeping at most one active $C$ is a quotient complex. The determinant-one change $(y^2,y^3)\mapsto(y^3,-y^2)$ acts by $(-1)^{R+n}$ on this component. The horizontal residue is invariant. In particular $R=2$ requires $s$ odd.

## The one-active-field quotient at $s=3$

Here $n=T-7>0$. The [integer matrix](scalar-axis.py) uses a column with one exterior label, a symmetric word excluding $a,\mu$, and a negative power of $a$ fixed by $s$. The power of $\mu$ is $n$ minus the active count. For labels $(i,j,c),(k,l,d)$ with $c,d=0$ for $D$ and $1$ for $C$, the bracket coefficient at $(i+k-1,j+l,c+d)$ is
$$
                  (j+1-c)k-(l+1-d)i
$$
when $c+d\le1$, and zero otherwise. Split the exterior label once for each ordered basis pair in increasing order. On an even power split off the new exterior label on the left, multiply by the signed exponent, and antisymmetrize. Both contributions have the same overall sign, which drops out of the kernel. Drop outputs regular in $a$.

In the last translation substitute $t\mapsto t+z$, with $z$ the shift. For the toric evaluation put
$$
 Y=\lambda D_{10}+\mu C_{00}+bD_{21}+cC_{11}+pD_{32}+qC_{22}.
$$
The letters $b,c,p,q$ here are mode amplitudes. Only the exterior $D_{00}$ supplies the translation, and $a=\lambda z$. A retained label $(i,j,c')$ in the shifted even field contributes the binomial factor $\binom{j+1-c'}i$ and shift power $j+1-c'-i$. Indeed $D_{j+1,j}=(j+1)(tu)^jD_{10}$ and $C_{jj}=(tu)^jC_{00}$. The label sums give total shift power $-1$ with the pole included. The four coefficients of $p,q,b^2,bc$ in this component of the residue are written
$$
              x\lambda^2\mu^n,\qquad y\lambda^3\mu^{n-1},\qquad
              d\lambda\mu^n,\qquad e\lambda^2\mu^{n-1}.
$$
No term with two active $C$ fields contributes to these four coefficients. A possible $c^2$ term drops out when taking the coefficient of $b$ below.

Ordered by active count zero and one, the differential matrix has block form
$$
                 \begin{pmatrix}A&0\\ nB&D\end{pmatrix}.
$$
Only differentiation of $\mu^n$ changes the count. Thus scaling the one-active part of each input and output by $n$ transports the $n=1$ kernel to this kernel. The test at one is a matrix calculation, independent of whether that count occurs at the specified weight. The [rational replay](scalar-axis.log) gives $714$ rows, $314$ columns, nullity $55$. The image in $(x,y,d,e)$ at one has reduced basis
$$
                 \begin{pmatrix}1&0&4/3&5/18\\0&1&0&17/6\end{pmatrix}.
$$
Rescale $y,e$ by $n$. Every global input therefore satisfies
$$
                      3d=4x,\qquad 18e=5nx+51y.                 \tag{1}
$$

## The two Euler equations

Use the [normal Euler variation](companion.md#the-normal-euler-variation-and-the-translation-area) at index two and at index one. The right hand sides use the scalar coefficient at $R=1$, zero by hypothesis. With $V_N=(tu)^r E_y/(3r+3)$, the action $[V_N,Y]+(tu)^rY$ on the term of index $j$ multiplies it by $(1+j/(r+1))(tu)^r$, since the diagonal field kills $tu$. Thus at $r=2$ the variations of $(p,q)$ are $(\lambda/3,\mu)$. At $r=1$ the variations of $(b,c,p,q)$ are $(\lambda/2,\mu,b,3c/2)$. In the second equation take the coefficient of $b$. This gives
$$
                 x+3y=0,\qquad d+e+x=0.
$$
With (1) these imply
$$
             0=\frac{5(n+5)}{18}x,\qquad x=y=d=e=0 .
$$
In particular both pure $D$ tests vanish at $s=3$, for the single index two and the pair of indices one. At the first nonzero length $m$ the area factors on these directions are units at $\lambda=0$. The [vertical and scalar bounds](scalar-multiplicity.md#degree-bound) already exclude $s<3$. Parity excludes $s=4$, so the first possible $s$ is at least five. Replacing $S=3$ by $S=5$ there adds six to the lower bound at $R=2$, proving the claim.

Run `python3 -IB scalar-axis.py | cmp - scalar-axis.log` here with Python FLINT.
