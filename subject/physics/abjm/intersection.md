# Crossing of two mobile intervals

**[P+C]** The [conifold product](mobile.md) gives the exact
generic count for $\min(r,n)\le3$, all positive $k,h$.
By [the separated construction](mobile_lift.md) the only
remaining case is $h=2k$ with opposite directions and lengths
one and two on the same orbit.

## Six colours

Inverting $p,q$ together interchanges the two directions
without changing either Bethe polynomial. Thus we can take
the shorter interval to start on the first node. Divide the
holonomies in the [common coordinate](octahedron.md) by the
value at their shared site. The limiting sites, with
multiplicity, are then

$$
 \begin{array}{c|c|c}
 &\text{values}&\text{classical factor at }z\\\hline
 \text{first node}&p^{-2},1,1&\theta z^{3k}\\
 \text{second node}&p^{-3},p^{-1},p&p^k z^{-k}/\theta .
 \end{array}
$$

Here $\theta$ is the first classical factor at the shared
site. The product on the length-one interval fixes the second
one. The longer interval automatically has product one.
The independent sources allow generic $\theta$ at any given
generic $p$. As the smaller rank is three, any remaining
colours are on a single node. Call their limiting sets
$E_1,E_2$, respectively. They are distinct roots of the
corresponding classical factor equal to one.

Put $q=p e^\epsilon$. Near $1$ write a first-node variable
as $e^z$. Write the two second-node neighbours as $p^{-1}e^L$
and $p e^R$. The first-node matter ratio for relative
holonomy $s$ is

$$
 M(s)=\frac{(s-q)(s-1/q)}{(s-p)(s-1/p)} .
$$

Its two neighbouring factors are

$$
 g_L(z)\frac{z-L-\epsilon}{z-L},\qquad
 g_R(z)\frac{z-R+\epsilon}{z-R}.
$$

The $g$ are analytic units equal to one at $\epsilon=0$.
At $L=R=z=0$ their first $\epsilon$ derivatives coincide,
both equal to $(p+p^{-1})/(2(p-p^{-1}))$ by expanding
the two hyperbolic sines of each ratio.
Absorb the $g$, the first classical factor and all other
second-node factors into $\Phi(z)$. The two first-node
logarithms near zero are the two local roots of

$$
 F(z)=(z-L)(z-R)-\Phi(z)(z-L-\epsilon)(z-R+\epsilon).
$$

At $\epsilon=0$ and $L=R=0$ this is
$(1-\theta e^{3kz})z^2$. By Weierstrass preparation write
$F(z)=H(z)(z-z_1)(z-z_2)$ with $H$ an analytic unit.
Only symmetric functions of $z_1,z_2$ are needed.

## Removing the shared roots

For the spectator $L$ the two reverse matter factors give

$$
 \prod_{i=1}^2\frac{z_i-L}{g_L(z_i)(z_i-L-\epsilon)}
 =\frac{\Phi(L)H(L+\epsilon)}{H(L)g_L(z_1)g_L(z_2)}.
 \tag{1}
$$

Indeed $F(L)=\Phi(L)\epsilon(L-R+\epsilon)$ and
$F(L+\epsilon)=\epsilon(L-R+\epsilon)$.
For $R$ use $H(R-\epsilon)/H(R)$ instead. These ratios
extend even across the apparent pole. We check below that
the final solutions avoid it.

Write $L=\epsilon l$, $R=\epsilon r_0$ and put
$c=\theta/(\theta-1)$. The two further neighbours at
$p^{-2},p^{-3}$ have logarithmic displacements
$\epsilon(l-w_2),\epsilon(l-w_2-w_1)$.
Use the first two prefixes on the left chain starting at
$p^{-3}$. Their leading equations fix

$$
 w_1=\frac1{1-p^{4k}/\theta},\qquad
 w_2=\frac1{1-p^{2k}}.
$$

They are simple by the [prefix calculation](vacua.md).
For nonadjacent factors let

$$
 K(s)=\left.\partial_\epsilon\log M(s)\right|_{\epsilon=0}
     =\frac{(p^{-1}-p)s}{(s-p)(s-p^{-1})}=K(1/s).
$$

The contributions from the extra singletons to the left
three-equation product and the right equation after (1) are

$$
 \begin{aligned}
 S={}&\sum_{\substack{v\in E_2\\\mathrm{colours}}}
       \big(K(v)+K(vp^2)\big)
      -\sum_{\substack{u\in E_1\\\mathrm{colours}}}
       \big(K(up^3)+K(up)\big),\\
 T={}&\sum_{\substack{v\in E_2\\\mathrm{colours}}}K(v)
      -\sum_{\substack{u\in E_1\\\mathrm{colours}}}K(u/p).
 \end{aligned}
$$

In (1) the first-order $g$ terms cancel. The derivative
$H'(0)/H(0)$ at zero deformation is $3kc$. The other weak
interactions among the six colours cancel as
$K(p^3)+K(p^3)-2K(p^3)$ on the left and
$K(p^3)-K(p^3)$ on the right. Subtract one from each product
and divide by $\epsilon$. The two limiting equations are

$$
 4kl+k(w_1-2w_2)+3kc+S=0,\qquad
 2kr_0-3kc+T=0 .
 \tag{2}
$$

For instance the first three classical variations on the
left give $-k(l-w_2-w_1)+3k(l-w_2)+2kl$.
The singleton variables have invertible pure classical
equations at the limit. Thus the two prefixes, the two
scaled equations and the singletons form an analytic
system with invertible triangular limiting Jacobian.

## Splitting and pole test

At $z=\epsilon y$ the leading monic quadratic from $F$ is

$$
 (y-l)(y-r_0)-c(1-r_0+l).
$$

With $d=r_0-l$, its discriminant is $d^2+4c(1-d)$,
and it avoids the four adjacent matter values
$l,r_0,l+1,r_0-1$ if $d\ne1$. Equation (2) gives

$$
 d=\frac94c+\frac14w_1-\frac12w_2+\frac{S-2T}{4k}.
$$

Both tests hold generically for **every** singleton selection.

* If $E_2$ is empty, approach $\theta=p^{4k}$. The term
  $w_1$ has a pole. Every $u\in E_1$ then has the form
  $p^{-4/3}$ times a root of unity, so all its $K$ arguments
  avoid $p^{\pm1}$. Thus $d$ has a pole and $c$ stays finite.
* If $E_2$ is nonempty, $E_1$ is empty. Approach $\theta=1$.
  Only a root $v=p\theta^{-1/k}$ can contribute a pole.
  Its $K(v)$ has principal part $k/(\theta-1)$, whereas
  $K(vp^2)$ stays finite. Hence $d/c$ tends to $2$ or $9/4$.
  Neither value is zero or four, so the discriminant has a
  double pole and $d$ is nonconstant.

This proves the lift is regular, with simple roots of the
eliminated polynomial. Conversely the [upper bound](mobile.md)
allows only one lift. This closes the three-pair calculation.

Run `python subject/physics/abjm/intersection.py` with
python-flint and SymPy. The [replay](intersection.py)
uses $q=p(1+\epsilon)$ with the same first derivative and
starts at the six velocities in (2) and the quadratic.
It solves the **original** equations by series elimination,
testing four unit pivots, all remaining pivots of order one,
and the resulting operators through order seven. The
[65 cases](intersection.log) cover $1\le k\le5$ and every
possible number of extra colours on either side.
