# Nonlinear vector ghosts on the cyclic charts

Use the [moving comparison](eight-pencil.md#the-normal-projection-at-arbitrary-weight) for a global class of degree $T+12$ and weight $5T$. On a chart let $R>0$ be the nonlinear normal index and $h$ the number of nonlinear vector ghosts before the contraction $H$. We prove three facts.

* For $h=1$ the normal cohomology testing the image is torsion-free in the spectral parameter at **every** index, including the repeated root.
* For arbitrary $h$ the first generic coefficient at fixed frame and $h$ vanishes on every line of primitive spectrum $(2,-3,1)$. There are further vanishing conditions at higher resonances.
* For $h=1$ a first nonzero generic coefficient of length $m$ requires $T\ge2R+5m-1$. In particular $R\le(T-9)/2$ there.

The first statement is local. The second and third use regularity of global classes before restriction. The first generic coefficient is taken on the commuting restriction, so its vanishing does not eliminate spectral torsion at $h\ge2$.

## A transverse section for the incoming rank

Use the auxiliary Hamiltonian variables $P,Q$ of [the cyclic chart](resonances.md#a-normal-lie-algebra-on-a-spectral-chart). The positive algebra has basis $P^iQ^j$ with $i+j\ge3$, $i-j\equiv0\bmod N$ and bracket coefficient $iv-ju$ against $P^uQ^v$. The weight is $i+j-2$. Write $\xi,c$ for its even form and odd vector coefficients. The normal differential at zero planar constant is denoted by $d$; its equations are
$$
       dc=-[c,c]/2,\qquad d\xi=-[c,M+\xi].
$$
Here $M$ acts by its linear commutator. On invariant words the contractions $\delta c=\xi$ and $H\xi_{ij}=(i+j-2)c_{ij}$ anticommute with $d$, and $[\delta,H]=2R$ at weight $2R$. Each contraction kills the other type of generator.

At $h=1$ the detecting cohomology is in exterior degree two of $\ker H$. To prove absence of torsion it suffices that the incoming map have its generic rank on the special fibre. In exterior degree one of $\ker H$ every element is uniquely $Hf$ for a polynomial $f$ of the even coefficients. Also
$$
                         dHf=0\quad\Longleftrightarrow\quad df=0 ,
$$
since $\delta df=0$ and $2R\ne0$. Its kernel therefore counts invariant functions of $M+\xi$ under the positive algebra, with the residual frame condition imposed. In the generic fibre there is one even toric coordinate of index $j$ for each $j\ge1$. By [the diagonal comparison](resonances.md#torsion-and-the-special-ranks) the dimension is the number of partitions of $R$.

At a distinct resonance $N\ge3$ the action of $M$ on this algebra vanishes. Work with jets of weight at most $2R$, which suffice since all nonlinear weights are positive. For $N>R+2$ every charge-zero word already uses only toric variables. Otherwise take the point $\xi=P^N$. Its adjoint action has image spanned by all allowed modes with $P$ exponent at least $N-1$, except $P^N$ itself. Indeed the preimage of $P^iQ^j$ is a nonzero multiple of $P^{i-N+1}Q^{j+1}$ whenever the latter is allowed. Among the claimed targets only $P^N$ has a preimage below the degree cutoff.

Consequently an invariant polynomial is determined by its restriction to the linear span of $P^N$ and
$$
                  P^i Q^{i+aN},\qquad 0\le i\le N-2,\quad a\ge0,
                       \qquad 2i+aN\ge3 .
$$
In fact the action map from the positive group times this linear section has surjective differential at the identity and $P^N$. Choosing a complement to the kernel gives a formal inverse there. This proves injectivity for polynomials without assuming that the orbit through $P^N$ is generic. For each of the displayed variables, charge zero requires $a$ copies of the coefficient of $P^N$ in the monomial. Its index including those copies is
$$
               \tfrac12\big(2i+aN-2+a(N-2)\big)=i-1+a(N-1).
$$
At $a=0$ these are $1,\ldots,N-3$. For $a\ge1$ the consecutive intervals start at $a(N-1)-1$ and end at $(a+1)(N-1)-2$. Thus every positive index occurs once, up to the weight cutoff.

At $N=2$ use the [nonzero nilpotent fibre](doubles.md#equivariant-coefficients-at-the-collision). The linear Hamiltonian is a nonzero multiple of $P^2$. Its bracket on the even-degree positive algebra reaches every mode except $Q^{2j+2}$ for $j\ge1$. The same action argument at $\xi=0$ leaves one coordinate per index, even before imposing the stabilizer condition. In both cases the kernel dimension is at most the number of partitions of $R$. Specialization of the finite free chart modules cannot decrease that dimension. Equality gives the generic incoming rank and proves the first assertion.

## An equation on the first toric coefficient

Fix the frame and $h$. On the commuting family take a first nonzero pair $(R,m)$ in increasing lexicographic order, where $m$ counts nonlinear letters of both types. The two [radial insertion identities](resonances.md#gluing-on-the-ordered-curve) apply with this $h$: the extra vector correction in the form insertion is linear in the nonlinear vector, and the vector insertion has no dependence on that vector. Thus every slot factors through the diagonal direction modulo $M$.

At a distinct resonance use
$$
 H_j=(PQ)^{j+1},\quad A_r=P^{r+N}Q^r,\quad B_s=P^sQ^{s+N},
             \qquad j,r,s\ge0.
$$
The linear action of $M$ is that of $vH_0$ on the whole positive algebra, with $v$ a local parameter. Indeed on $A_r$ the eigenvalue is $N\lambda_1+(N-l)\lambda_2=-Nv$ at the varying diagonal matrix. On the chart choose an ordinary normal cocycle annihilated by $\delta$, using the chain projector $\delta H/(2R)$. Its toric restriction is the prescribed ordinary class, since on toric letters the differential vanishes. Counting $v$ and every nonlinear letter with degree one makes $d$ homogeneous of degree one. Retain the homogeneous part of degree $m$. Its toric value $\Gamma$ is independent of $v$, because all its shorter toric terms vanish identically. In particular $\Gamma$ is exactly the value of the leading coefficient at the spectral point. This argument retains shorter **charged** terms with powers of $v$.

Write $u_j,z_j$ for the odd and even toric coefficients of $H_j$, $j\ge1$. We claim
$$
  \delta\Gamma=0,\qquad
  \sum_{j\ge1}j(j+1)(n+j+1)u_j\partial_{z_{n+j-1}}\Gamma=0
                   \qquad(n\ge N-2).                              \tag{1}
$$
All sums are finite on a fixed coefficient. For the second relation, call the retained cocycle $\alpha$. Evaluate its differential on the ordered exterior arguments $A_r,H_{j_1},\ldots,H_{j_h}$ at the even input
$$
                vH_0+\sum_{l\ge1}z_l H_l + \beta B_s .
$$
Take the coefficient of $\beta$. The needed brackets are
$$
 [A_r,B_s]=N(n+2)H_n,\quad n=N-2+r+s,\qquad
 [A_r,H_j]=N(j+1)A_{r+j},\quad [H_j,B_s]=N(j+1)B_{s+j}.
$$
On arrays indexed by $r,s$ let $x,y$ shift the first and second index up by one respectively. Denote by $G_{r,s}$ the even derivatives of $\alpha$ in $A_r,B_s$ on the toric exterior arguments. Denote by $D_{r,s}$ the derivative in $B_s$ of $\alpha$ with $A_r$ as its first exterior argument and the other arguments toric. If $h=0$ this second array is zero. The coefficient equation divided by $N$ is
$$
 (n+2)\partial_{z_n}\Gamma
    =-\left(v+\sum_{l\ge1}(l+1)z_l x^l\right)G
       -\sum_{j\ge1}(j+1)(x^j-y^j)u_j\wedge D .                  \tag{2}
$$
Here the left side is also an array. The two terms in the difference come from the exterior bracket with $A_r$ and the action of the corresponding toric argument on $B_s$. The shifts commute and are nilpotent on these finite arrays. Substitute $-\sum_l(l+1)z_l x^l$ for $v$ in (2), acting on the array coefficients. This operation is made **after** differentiation. It kills the first term and preserves the left side. Exterior multiplication by
$$
         \sum_{j\ge1}(j+1)(x^{j-1}+x^{j-2}y+\cdots+y^{j-1})u_j
$$
kills the second term because the latter has this factor times $x-y$. On the left all $j$ shifts increase $n$ by $j-1$. This proves (1), with no division by an operator on arrays.

Anticommutation with $\delta=\sum_j z_j\partial_{u_j}$ now gives the simultaneous action on both kinds of letters. At $N=3$, choosing $n=1$ gives the diagonal operator with strictly positive eigenvalue $j(j+1)(j+2)$ on each letter. Thus $\Gamma=0$ for every $m,h$.

## Higher cyclic spectra

Put $d=N-3\ge1$ in this section. A nonzero leading value at this resonance requires
$$
             R\le d\left(m+\binom{h+1}2\right)+\frac{h(h+3)}2 .   \tag{3}
$$
To prove it, use the coordinates $w_j=z_j/(j+2)$ and $\theta_j=u_j/(j+2)$. Write $c_j=j(j+1)(j+2)$. The simultaneous operators obtained from (1) annihilate $\Gamma$ and have the form
$$
 L_r=\sum_{j\ge1}c_j
              (w_j\partial_{w_{j+r}}+\theta_j\partial_{\theta_{j+r}}),
                          \qquad r\ge d.
$$
Their Lie algebra contains the same shift with an extra factor $(j+1+r/2)^{2p}$ whenever $p\ge1$ and $r\ge(p+1)d+1$. Indeed commute $L_d$ with the shift $r-d$ carrying exponent $2p-2$. Writing $x=j+1+r/2$, $a=d-r/2$, $b=d/2$, the extra factor after removing $c_j$ is
$$
 ((x+a)^3-(x+a))(x+b)^{2p-2}
       -((x-a)^3-(x-a))(x-b)^{2p-2}.
$$
This is even of degree $2p$ with leading coefficient $(2p+4)d-3r<0$. Subtracting the lower powers proves the assertion inductively.

Let $K$ be the greatest index used. If $K\ge(h+1)(d+1)+1$, take $r=K-i$ successively for $1\le i\le h+1$. Only $1\le j\le i$ act. Polynomials of degree at most $i-1$ in $(j+1+r/2)^2$ distinguish these labels. Hence
$$
                    (w_i\partial_{w_K}+\theta_i\partial_{\theta_K})\Gamma=0
                         \qquad(1\le i\le h+1).
$$
For $h>0$ invert $w_1$. The derivative $\partial_{\theta_K}\Gamma$ is killed by the $h$ independent exterior factors $\theta_i-w_i\theta_1/w_1$, $2\le i\le h+1$. Its degree is $h-1$ so it vanishes. The derivative in $w_K$ then vanishes too. For $h=0$ the first equation alone suffices. This contradicts maximality, proving $K\le(h+1)(d+1)$.

If $K>d$, the equation from $L_{K-1}$ implies that $\partial_{\theta_K}\Gamma$ is nonzero. This derivative is again invariant under all $L_r$, since their coefficients on the active variables have index strictly less than $K$. It lowers length and exterior degree by one. In exterior degree zero the same equation forces $K\le d$. Repeating, the total index is bounded by
$$
                   d(m-h)+(d+1)\sum_{i=1}^h(i+1),
$$
also if $K\le d$ at any earlier step. This is (3).

For $h=1$ a second necessary inequality is
$$
                           R\le1+2d(m-1).                         \tag{4}
$$
Write $\Gamma=\sum_i \theta_i p_i(w)$ and abbreviate differentiation in $w_n$ by $\partial_n$. Equation (1) becomes $\sum_i w_i p_i=0$ and
$$
                c_1\partial_n p_j=c_j\partial_{n+j-1}p_1
                              \qquad(n\ge d+1).
$$
Commuting the two derivatives of $p_j$ shows that $\partial_a\partial_b p_1$ depends only on $a+b$ when $a,b\ge d+1$. Indeed use $j=2$ to transfer one unit between the indices. Differentiate the first equation in $w_n,w_k$ with $n,k\ge d+1$. With $l=n+k-1$ this yields
$$
  (c_n+c_k)\partial_l p_1
   +\sum_{i\ge d+1} c_i w_i\partial_i\partial_l p_1
   +\sum_{i\le d}c_i w_i\partial_k\partial_{n+i-1}p_1=0 .
$$
The last sum raises the degree in $w_1,\ldots,w_d$ by one. The operator on $\partial_l p_1$ in the first two terms has strictly positive eigenvalues. If $R-1>2d(m-1)$ then every monomial in $p_1$, of length $m-1$ and index $R-1$, uses some index $l\ge2d+1$. At the least degree in the low variables this contradicts the equation for that $l$. Thus $p_1=0$. The other $p_j$ are then independent of every high $w_n$, and differentiation of $\sum_i w_i p_i=0$ kills $p_n$ for $n\ge d+1$. The remaining index is at most $dm$, impossible as $m\ge2$. This proves (4).

## Multiplicity from commuting powers

Fix an occupied list of $m$ indices of sum $R$. Choose a nonzero component with exterior index set $I$ of size $h$. Its remaining slots, with repetitions, will be called the even slots. Write $\Phi$ for the corresponding [leading area coefficient](vertical.md#the-leading-scalar). Then $\Phi$ vanishes on each repeated-root line to order at least
$$
           \max\left(0,\ R+m-2\sum_{i\in I}(i+1)\right).            \tag{5}
$$
At a distinct cyclic resonance it vanishes to order at least
$$
          \max\left(0,\ \#\{\text{even slots of index at least }N-2\}
                                  -\sum_{i\in I}(i+1)\right),     \tag{6}
$$
in addition to the order-one conditions (1), (3), (4) when applicable. Take the stronger bound on each line.

Indeed let $Y$ be the auxiliary Hamiltonian representing the linear action and the nonlinear even input together. Its degree-two part in a diagonal frame is $vPQ$ for a local linear parameter $v$. For $N=2$ use the full traceless block before diagonalizing; the eliminated scalar matrix acts trivially on the lifted modes. Evaluate the cocycle on the $h$ exterior arguments
$$
                             Y^{i+1},\qquad i\in I ,
$$
where multiplication is ordinary polynomial multiplication of Hamiltonians. These are positive allowed modes. They commute with one another and with $Y$, so coboundaries vanish and the cocycle equation with one additional vector gives invariance of the resulting scalar function under every positive Hamiltonian change. Its lowest possible nonlinear degree in the even modes is $m-h$ on the toric family. At that degree the selected coefficient is the original one multiplied by $v^{\sum_{i\in I}(i+1)}$, up to a nonzero constant. At generic $v$ the same scalar has no shorter term on arbitrary even modes, and its leading tensor kills every off-diagonal argument. This follows by differentiating invariance successively in nonlinear length, as for [the scalar projection](companion.md#the-normal-euler-variation-and-the-translation-area). The area factors on the chosen toric directions are units along all the invertible diagonal spectra. Applying the [distinct-root multiplicity calculation](scalar-multiplicity.md#eigenvalue-divisors) to this scalar function proves (6).

At a double root take the diagonal block Hamiltonian $vPQ$ to $vPQ+\tau P^2$ by the linear shear $Q\mapsto Q+\tau P/v$. The scalar function is regular in the full block at this matrix, by the equivariant coefficient comparison. In each even slot of index $j$ evaluate on $Q^{2j+2}$ before undoing the shear. Its toric projection after the inverse change has coefficient $\binom{2j+2}{j+1}(-\tau/v)^{j+1}$. Hence the scalar tensor in the diagonal frame vanishes to order at least the sum of $j+1$ over the even slots. Removing the factor from the exterior arguments gives (5). This computation concerns the first generic tensor. The special rank calculation in the first section uses the nonzero nilpotent fibre independently.

## One exterior ghost

For $h=1$ fix a nonzero occupation list. The condition $\delta\Gamma=0$ on the generic toric coefficient forces at least two different positions for its exterior index with nonzero coefficients: replacing the odd letter by the even one gives the same monomial for every placement. Choose the smaller index $i$. Then $R\ge i+(i+1)+(m-2)$ and (5) gives order at least $2m-3$ at each of the three double roots. At each of the six cubic lines (1) gives order at least one. By the [vertical pole bound](vertical.md#the-vertical-puncture), $(\det M)^{m-1}\Phi$ is a polynomial of degree $T-2R+m-2$, since $R\ge3$ and $T-R\ne0$. Thus
$$
                 T-2R+m-2\ \ge\ 3(2m-3)+6 ,
                 \qquad T\ge2R+5m-1 .
$$
If the first $S$ nonnegative symmetric counts vanish in the vertical calculation, the latter lower bound increases by $3S$. For example, at $R=3,h=1$ the [three ranks](vertical.md#ordinary-ranks-and-the-pole-bound) give $T\ge24$. At $R=8,h=1$ even $S=0$ gives $T\ge25$.

Run `python3 -IB cyclic-leading.py | cmp - cyclic-leading.log` for the [finite checks](cyclic-leading.log). These check the transverse section, commutators and the combined spectral differential through small indices. The modular test for leading terms compares ranks with and without the chosen toric columns and serves as a check over the indicated finite field. The characteristic-zero conclusions follow from the arguments above.
