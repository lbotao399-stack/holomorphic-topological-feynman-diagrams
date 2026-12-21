# A solution of the four-plane scalar equations at every order

Use the [rank-four restriction and the two sewing formulas](../README.md#scalar-equations-and-the-recovered-third-primitive) at unit cubic coupling and canonical sign $+1$. Here $g$ indexes the order of the curvature deformation. It will be the genus of an auxiliary algebraic curve. Take $L_{2g+3}$ to be the scalar of the **action coefficient** in the deformation parameter, including its sign. Thus $L_3=1$. The construction below solves the scalar equations and keeps the required derivative bounds. It does not assume a geometric model for the unrestricted five-dimensional contacts.

## Intersection formula

Let $\overline{\mathcal M}_{g,n}$ denote the stack of stable genus-$g$ curves with $n$ labelled marks, $\lambda_g$ the top Chern class of the Hodge bundle of dualizing differentials and $\psi_i$ the first Chern class of the cotangent line at mark $i$. Take $\lambda_0=1$. On a conserved list of scalar charges $a_i$, write $a_A$ for their sum on the subset $A$. Use the divisor
$$
 \Theta_g(a)=
 \frac12\sum_{\substack{i\\\mathrm{marks}}}a_i^2\psi_i
 -\frac12\sum_{\substack{(h,A)\\\mathrm{separating\ divisors}}}
 a_A^2\delta_{h,A}.
$$
The second sum counts each stable split once, identifying $(h,A)$ with $(g-h,A^c)$. The nodal curve has the marks in $A$ on the genus-$h$ side. Let $p^{(r)}$ be the list of components in covector direction $r$ of the conserved four-dimensional momenta. Set
$$
 \boxed{\displaystyle
 L_{2g+3}(p)=24^g
 \int_{\overline{\mathcal M}_{g,2g+3}}
       \lambda_g\prod_{r=0}^3
       \frac{\Theta_g(p^{(r)})^g}{g!}.}
 \tag{4}
$$
The dimension is $5g$ and the codimension is $g+4g$. At $g=0$ the integral is one.

We use the [compact-type theta formula and its power relation](https://arxiv.org/pdf/1601.02871#page=7), Clader–Janda, Sections 2.1–2.2. On the locus of tree dual graphs the displayed divisor is pulled back from the normalized principal theta divisor by the degree-zero Abel–Jacobi section. The normalization is trivial on the zero section. The two orientations of each split in their (6) give the factor $1/2$ here. Consequently

* $\Theta_g(a)^{g+1}=0$ on this locus.
* At a separating node the restriction is the sum of the divisors for $(a_A^{\rm list},-a_A)$ and $(a_{A^c}^{\rm list},a_A)$, where the superscript means the individual charges. Indeed the Jacobian is a product, and the node charges give degree zero on each side.
* A zero charge pulls the divisor back by forgetting that mark and stabilizing.

These identities hold first for integral charges and then by polynomiality. In genus zero the divisor is zero. The identities may be used under $\lambda_g$ on the whole stack. By Chow localization the difference is supported on the nonseparating boundary. Every cycle there is a rational pushforward from the gluing of two extra marks on a connected genus-$(g-1)$ curve. The Hodge bundle there has the trivial residue line as quotient, so its top Chern class pulls back to zero. At a separating node the Hodge bundle instead splits, giving $\lambda_h\lambda_{g-h}$.

In particular the polynomial (4) is symmetric and has degree $8g$. For two conserved charge lists $a,b$ differentiate $\Theta_g(a+t b)^{g+1}=0$ once. Thus $\Theta_g(a)^g$ kills the cross term of the two lists. This proves invariance of (4) under adding one coordinate row to another by infinitesimal shear. Rescaling one row has exponent $2g$, so the determinant character is $2g$.

## The separating equation

At $N=2g+4$ marks write $k_A$ for the momentum sum in $A$. For a labelled split with $|A|=2h+2$, put
$$
 D_i=\frac12
 \sum_{\substack{0\le h\le g,\ i\in A,\ |A|=2h+2\\
                  \mathrm{labelled\ sewings}}}
 k_A L_{2h+3}(p_A,-k_A)
       L_{2(g-h)+3}(p_{A^c},k_A).
 \tag{5}
$$
Here $p_A$ inside an argument denotes the list. The components of $D_i-D_j$ receive contributions only from splits separating $i,j$. The two orientations have opposite $k_A$, so their difference cancels $1/2$ with positive sign on the side containing $i$.

Differentiate the same power relation on $\overline{\mathcal M}_{g,N}$ by increasing $a_i$ by $t$ and decreasing $a_j$ by $t$. After division by $g+1$ this gives
$$
 \Theta_g(a)^g
 \left(
   a_i\psi_i-a_j\psi_j
   -\sum_{\substack{(h,A),\ i\in A,\ j\notin A\\
                     \mathrm{separating\ divisors}}}
          a_A\delta_{h,A}
 \right)=0
$$
on compact type. Use each of the four coordinate rows in turn, divide by $g!$ and multiply by the other three normalized powers and $24^g\lambda_g$. At each node the binomial expansion in one row has coefficient $1/(b!(g-b)!)$ for powers $b,g-b$. Powers above the genus of either component vanish, so $b=h$ on the first. Thus the first component has codimension $5h$ and dimension $3h-3+|A|+1$. This requires $|A|=2h+2$. Both components carry labelled marks, so no exchange factor occurs. The powers of $24$ split as well. Integration now gives
$$
 D_i-D_j=p_i c_i-p_j c_j,\qquad
 c_i=24^g\int_{\overline{\mathcal M}_{g,N}}
         \psi_i\lambda_g\prod_{r=0}^3
                  \frac{\Theta_g(p^{(r)})^g}{g!}.
 \tag{6}
$$
This is precisely the common-covector condition modulo the momentum lines.

For $g>0$ combine $h=0,g$ in (5). For each pair of marks the contribution equals its momentum sum times the scalar of the fused list, times the indicator that the pair contains $i$ minus $1/2$. Drop the common half-sum and the multiples of $p_i$. The result is (2) of the [four-plane calculation](../README.md#scalar-equations-and-the-recovered-third-primitive). The other terms give its (3), once per unequal pair of orders and with $1/2$ for equal orders. Positive-loop heat terms on these waves have zero fifth-direction holomorphic circuit rows. The equations proved here are the resulting scalar equations, without claiming that they supply all components of a five-dimensional vertex.

## Soft marks and the first coefficient

For $g\ge1$, at $p_i=0$ all theta factors pull back under forgetting $i$. This forces zero by dimension. To test the linear term change one component of $p_i$ and compensate at $j$. In the differentiated divisor the $\psi_i$ term is zero. The pushforward of $\psi_j$ is one from the two-point tail carrying $i,j$. The only divisors in the displayed derivative pushing to the full base are tails carrying $i,k$ with $k\ne i,j$, each with multiplicity one. Thus the pushforward of the differentiated divisor equals
$$
 -a_j-\sum_{\substack{k\ne i,j\\\mathrm{marks}}}a_k=0 .
$$
All remaining factors pull back. The scalar vanishes to order at least two at every zero momentum. For $2g+3\ge7$ the [depth argument](../README.md#ward-equations-on-the-restricted-interaction) therefore supplies simultaneous two-derivative representatives.

At genus one the determinant character fixes the polynomial up to a scalar. Use four coordinate covectors and their negative sum. The four charge lists are differences between mark $i$ and mark $5$, for $1\le i\le4$. The [genus-one identity](https://arxiv.org/pdf/1602.04705#page=15) $12\lambda_1=\delta_{\rm irr}$ follows by pulling back the discriminant divisor of the weight-twelve elliptic modular form from $\overline{\mathcal M}_{1,1}$. Gluing two labelled points $x,y$ on a rational curve has degree two there. Thus $\lambda_1$ is the pushforward of $1/24$ from $\overline{\mathcal M}_{0,7}$. Use the displayed divisor representative before this pullback.

On the rational space $\psi_i+\psi_5$ is the sum of the divisors separating $i,5$, as follows from $\Theta_0=0$. The pulled-back separating terms subtract exactly those with $x,y$ together. Hence the pulled-back theta divisor is half the sum of the two splits of $i,5,x,y$ separating both pairs, pulled back from $\overline{\mathcal M}_{0,4}$. It is the pullback of one point class. Fixing $5,x,y$ leaves one independent point for each of the four remaining marks. The four cross ratios therefore give a map of degree one to $(\mathbb P^1)^4$. The product has integral one, so
$$
                L_5(p)=\det(p_1,p_2,p_3,p_4)^2 .
$$

## Signs on the known primitives

At unit coupling the [calibrated relation](../../README.md#the-fourth-coefficient) is $u=1024\cdot24^3\pi^{10}\lambda^3$, where $\lambda$ here is the deformation parameter. The action with a candidate fourth-order subtraction reads
$$
 I+\lambda J+\lambda^2 K-uB-\lambda u C,\qquad QC=R_4 .
$$
The order-two scalar equation is $QK=-\{J,J\}/2$. Thus (4) has the sign of $J,K$ and the **negative** of the scaled third and fourth primitives. At orders three and four its equations for $B,C$ on the plane are
$$
 \begin{aligned}
 Q(1024\cdot24^3\pi^{10} B)&=\{J,K\},\\
 Q(1024\cdot24^3\pi^{10} C)&=-\{J,1024\cdot24^3\pi^{10}B\}
                                       +\tfrac12\{K,K\}.
 \end{aligned}
$$
The [seven- and nine-input ranks](../README.md#scalar-equations-and-the-recovered-third-primitive) and the [eleven-input rank](../eleventh.md) identify these scalars uniquely. In particular (4) at $g=4$ gives minus the polynomial of the 223 stored columns on every balanced input. At orders above four the construction proves existence for the scalar equation.

## A nonzero value at every order

This computation applies to **any** sequence obeying the scalar equations, determinant characters, derivative bounds and the given $L_3,L_5$. Take $g$ copies of $e^0$, $g$ copies of $e^1$, two more covectors $p,q$ and the unique balancing covector. Write
$$
 [p,q]=\det(e^0,e^1,p,q).
$$
There are only four independent covectors before imposing the determinant character. Thus
$$
 L_{2g+3}\big((e^0)^g,(e^1)^g,p,q,-g(e^0+e^1)-p-q\big)
          =a_g[p,q]^{2g},\qquad a_0=a_1=1 ,
$$
where the powers in the argument denote repeated slots.

In the output of (5) retain the same repeated covectors, now with four additional momenta $p_1,\ldots,p_4$ restoring balance. For $i=1,2,3$ use the transverse vector $v_i$ defined by $q(v_i)=[p_i,q]$ for all $q$. Put $x=[p_1,p_2]$, $y=[p_2,p_3]$, $z=[p_3,p_1]$. Then
$$
 yv_1+zv_2+xv_3=0,\qquad
 yD_1(v_1)+zD_2(v_2)+xD_3(v_3)=0 .
$$
The second equality follows from the common covector and transversality.

At order $h\ge2$ more than $h$ repeats of either direction kill the scalar. Indeed those slots have total degree at least twice their number before balance, whereas scaling their common direction, including components of the other slots in that direction, has exponent $2h$. The representative can be projected onto the determinant character before balance. At $h=1$ the same conclusion follows from the determinant square by conservation. Thus two positive orders must receive exactly $h$ and $g-h$ copies of **each** repeated direction. A cubic side containing a repeated slot contributes zero to the displayed test. If it contains a marked vector, its momentum sum annihilates that vector, and otherwise the vector relation kills the opposite contribution.

The surviving cuts therefore split the four extra momenta into pairs. For $12|34$, keep the $12$ orientation after cancelling the factor $1/2$. Its momentum sum evaluates on $yv_1+zv_2$ to $x(y-z)$, and $[p_3,p_4]=y-z$. The $h$th term is
$$
       \binom gh^2 a_h a_{g-h}\, x^{2h+1}(y-z)^{2(g-h)+1}.
$$
The two other cuts give the cyclic permutations of $x,y,z$. They range freely on a dense open set in the transverse two-plane. Divide by $(g!)^2$ and form the odd power series
$$
 F(x)=\sum_{\substack{g\ge0\\\mathrm{orders}}}\frac{a_g}{(g!)^2}x^{2g+1}.
$$
The identities at all orders are
$$
 F(x)F(y-z)+F(y)F(z-x)+F(z)F(x-y)=0 .
$$
Differentiate once at $z=0$ to get $F(x-y)=F(x)F'(y)-F(y)F'(x)$. Two derivatives at $y=0$ give $F''(x)=F'''(0)F(x)=6F(x)$. Hence
$$
 F(x)=\frac{\sinh(\sqrt6\,x)}{\sqrt6},\qquad
 \boxed{\displaystyle a_g=\frac{6^g(g!)^2}{(2g+1)!}} .
$$
The same coefficient argument works through a finite order if only that many scalar equations are known.

## Independent integral check

Take $p=e^2,q=e^3$ and forget the $2g$ repeated slots. The last two theta factors pull back from $\overline{\mathcal M}_{g,3}$. Each of the first two normalized powers has degree $g!$ along its $g$ moving marks. On a smooth curve it pulls back one point class of the Jacobian along the ordered Abel sum translated by the balancing mark. A generic degree-$g$ line bundle has exactly one effective divisor by Riemann–Roch, with $g!$ orderings. This computes the codimension-zero pushforward, since the two sets of moving marks are independent on the dense open. The two degrees cancel the remaining factorials. For $\Theta_{ij}$ denoting the divisor with charges $+1,-1$ at $i,j$ and zero elsewhere,
$$
 a_g=24^g\int_{\overline{\mathcal M}_{g,3}}
           \lambda_g\Theta_{13}^g\Theta_{23}^g .
$$

The [replay](check.py) expands one factor at a time by
$$
 2\Theta_{ij}=\psi_i+\psi_j-
 \sum_{\substack{(h,A),\ i\in A,\ j\notin A\\
                 \mathrm{separating\ divisors}}}\delta_{h,A}.
$$
An uncut pair remains on its component. A cut pair gives the sum of the two pairs with the respective node marks. For the remaining cotangent powers $d_i$ use [Faber–Pandharipande, Theorem 1 and (4)](https://arxiv.org/pdf/math/9908052#page=4),
$$
 \int_{\overline{\mathcal M}_{g,n}}\lambda_g
         \prod_{i=1}^n\psi_i^{d_i}
 =\frac{(2g-3+n)!}{\prod_{i=1}^n d_i!}
           [t^{2g}]\,\frac{t/2}{\sin(t/2)},
 \qquad \sum_{\substack{1\le i\le n\\\mathrm{marks}}}d_i=2g-3+n.
$$
The [first seven positive orders](check.log) give
$$
 1,\quad \frac65,\quad \frac{54}{35},\quad \frac{72}{35},\quad
 \frac{216}{77},\quad\frac{3888}{1001},\quad\frac{3888}{715}.
$$
Directly summing the masks of [the third primitive](../ninth.json) and [the fourth primitive](../eleventh.json) gives $-54/35,-72/35$, respectively, with the two negative signs required above. Each assignment has multiplicity $(g!)^2$ from the repeated labels. The largest absolute minor is $g$ and $11!\,4^8<2^{63}$ bounds every integer column sum. The final contractions are rational.

A [second recursion](genus_two.py) works directly on all the marked momenta and does not use the sewing equation. Remove one divisor in direction $r$ with exponent $j>0$. Divide by $2j$, increment the cotangent exponent at each mark in turn with multiplier $(p_i^{(r)})^2$, and subtract the stable separating splits with multiplier $(k_A^{(r)})^2$. Distribute the remaining divided powers on both components in every possible way with coefficient one. At a new node both cotangent exponents start at zero. Ending with the same cotangent integrals gives [two genus-two checks](genus_two.log) against the seven-input primitive. Append each triple below to the first four coordinate covectors.
$$
 \begin{aligned}
 ((-1,-1,0,0),(0,0,-1,0),(0,0,0,-1))&\longmapsto\frac65,\\
 ((1,0,1,-1),(-1,2,-1,1),(-1,-3,-1,-1))&\longmapsto\frac{346}5 .
 \end{aligned}
$$

Run with Python and NumPy.

```sh
python3 -IB check.py | cmp - check.log
python3 -IB genus_two.py | cmp - genus_two.log
```
