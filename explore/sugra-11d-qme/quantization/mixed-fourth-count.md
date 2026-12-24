# Four scalar exterior letters at every order

Put $T=2k-3$ for $k\ge7$. In the absolute group of degree $T+12$ and principal weight $5T$ with support on $F_0=0$, **the restriction of every global class to scalar exterior count four in the mixed frame vanishes**. The result is about the image of restriction, without any hypothesis on the lower interactions.

## The last translation

The [frame degrees](mixed-low.md) leave only $h=14$. At $T=11,13$ the entire component is zero by the [seventh](mixed-frame-image.md#the-order-of-restriction) and [eighth](eight-frame.md) order comparisons. Take $T\ge15$.

Use the [fixed scalar complex](mixed-three-square.md#an-absolute-scalar-complex-with-one-supported-coefficient) $C$ with the torus ghost retained, and the last scalar constant $f=Y_{0,1}$. Write $n$ for the exterior count here and $e$ for excess before the last support shift. The [translation residue](mixed-three-square.md#returning-to-the-mixed-representative) adds one exterior letter. Hence we need
$$
 H^5(C[f^{-1}]/C)=0
 \quad\text{at}\quad
 S=5T,\qquad P=0,\qquad e+n=4T+14.
$$
By [inverting the last constant](mixed-three-square.md#inverting-the-last-constant), $H^5(C[f^{-1}])$ uses only absolute planar degrees four and five at weight $2T$. They vanish by [planar vanishing](planar-six.md) and the filtration by linear fields. It remains to show $H^6(C)=0$.

At $n=6$ let $b$ count the $D$ letters, $L_Y$ count commuting letters, $V$ be the sum of first indices, and $W,m$ be the sums of second indices on commuting and exterior letters respectively. The [weights](quadratic/regular/pairs.md#weight-bounds-and-filtrations) give
$$
      V=13-b,\qquad W=T-7+b,\qquad m-L_Y=(T+7)/2.
$$
Thus $L_Y\ge1$ and $m\ge12$. Filter by $L_Y$ and then by $b$ as in the [three-letter calculation](mixed-positive-witt.md#the-regular-complex). The preserving bracket consists of the line fields $e_j=z^j\partial_z$ for $j\ge0$ acting on the positive ideal $I$ of [(3)](mixed-three-square.md#ordinary-scalar-cochains). A labelled commuting argument of second index $w$ has action
$$
                g\partial_z+(1+w/2)g'
$$
for $g\partial_z$, and trivial action of $I$. Use ordered commuting arguments and take the required symmetries at the end by averaging. Write $M$ for their tensor of Taylor duals.

Take the ideal first in the Hochschild–Serre sequence. For ideal degree $N$ the relevant term is
$$
 H^{6-N}(\operatorname{Vect}(z),H^N(I)\otimes M).
$$
Only the Euler weight zero is needed. In fact the total weight on test words is $V+L_Y+W/2-m-6+b/2=0$. The term at $N=6$ has no invariants. On the tensor of Taylor duals the translation is multiplication by the sum of frequencies up to sign, so the highest power of any one commuting frequency proves injectivity even with the action on $H^6(I)$. Degree zero of the ideal is empty at positive $m$. Degrees one through three vanish by the [low ideal calculation](mixed-three-square.md#one-and-two-ideal-arguments), since the ideal frequency degree $d$ satisfies $0\le d\le13-b$ and $d-m-4+b/2<0$.

## Translation and the top frequency degree

Set $D=13-b$. The action of $e_j$ on the ideal cohomology changes $d$ by $1-j$. The eigenvalue of $e_1$ is
$$
                 \lambda=m+N-b/2-d
$$
by the bracket of the line fields with $E_i,B_i$. Translation $e_0$ is injective in degrees $0\le d\le D$ for $N=4,5,6$. Indeed if $e_0v=0$ then
$$
     e_0(-e_2)^r v=-r(2\lambda+r-1)(-e_2)^{r-1}v .
$$
For a nonzero $v$ take the first $r$ killing $v$ by $(-e_2)^r$. Such an $r\le d+1$ exists and the factor is nonzero. The same argument holds through $d=D+1$ in degree six. It also works over $\mathbb F_{251}$ in the tests below since $m\le27$, $r\le15$ and both factors are between one and $250$. Hence vanishing at $D$ implies vanishing in the whole required range.

Apply the [position calculation](mixed-positive-witt.md#a-moment-calculation-with-the-position-zero-included) at $d=D$. Its positive Witt degree parameter is distinct from $D$. In its notation, for $a$ quotient positions, $c$ free roots, $s$ alternating tails, parent list $p_i$ and exponent list $\alpha$, the parameter is
$$
 m+b-\binom{a+1}2-as-c-s+
       \sum_{\substack{1\le i\le a\\p_i<i}}p_i ,
 \qquad |\alpha|=D-N+2b+s,\quad q=N-a-c-s .
$$
Here $q$ is the number of positive Witt arguments. Use the same [integer polynomial minors](mixed-positive-witt.md#uniform-witt-rank-certificates), allowing a larger starting degree for forward differences. With four free variables the only possibility is $N=5$, $a=1$, $s=4$, $p_1=0$, $q=0$. The four tails have action coefficients $A_i=1,B_i=2$ and no pair term. The [alternating calculation](origin/plane-seven.md#alternating-tails) leaves just degree six. With no free variables use the two Goncharova weights, or weight zero at $q=0$.

The [replay](mixed-fourth-count.py) gives the following counts, including the assignments of $b$ and the parameter offset from $m$ in the third column.
$$
\begin{array}{c|r|r|r|r}
 N&\text{systems}&\text{with offsets}&
 \text{remaining pairs }(m,b),\ m\ge12&\max m\\\hline
 4&87&216&7&16\\
 5&311&1009&33&27
\end{array}
$$
These are bounds for every $m$. No cutoff on $T$ was used.

## Detecting the remaining classes

On Taylor test arguments $z^u,z^v$ of indices $i,j$ the [exterior boundary](mixed-fourth-count.cpp) fuses an $E$ with an $E$ or $B$ at index $i+j$, power $u+v-1$ and coefficient
$$
                2(i+1)v-2(j+\gamma)u,
 \qquad \gamma=1\ \text{or}\ 1/2
$$
respectively. This doubles the boundary. Use the usual exterior signs, with the fused letter first before sorting. The complex has constant $d-N$. Jacobi gives zero composition over the integers. For the rank of the incoming boundary one may delete the coordinates of a middle subset mapped independently by the outgoing boundary. Projection away from them is injective on cycles. All ranks used as lower bounds are over $\mathbb F_{251}$.

In degree four the two ranks give the full dimension for all seven pairs. For example $m=15,b=1$ gives $33312=3910+29402$. In degree five with $a=5$ possible, use the full complex again. At $m=13,b=2$ this gives $103209=22848+80361$.

For the other pairs let $r$ be the largest possible $a$, either one or two. Count $a$ by all $B$ letters and the $E$ letters of $z$ power at least two. Let $A$ be the subcomplex of chains with $a\le r$. Restriction to $A$ detects degree-five cohomology of the full complex. Indeed a class restricting to zero can first be changed by a boundary to vanish there. In the remaining filtration $a>r$ every preserving group at degree five vanishes by the position calculation.

Enlarge $A$ to $B$ by allowing $a=r+1$ if at least one $E$ has power exactly two. This is still a subcomplex. If fusion involves the last such $E$, fusion with another quotient letter drops $a$, and fusion with a lower $E$ drops $a$ or preserves a quadratic letter. Write $U=B/A$. For a chain complex $X$ write $r_j(X)$ for the rank of its boundary from degree $j$. The dimension of the image from $H^5(B)$ to $H^5(A)$ is
$$
             \dim A_5-r_5(A)-r_6(B)+r_6(U).                 \tag{1}
$$
Indeed dualize to homology. The boundaries in $B$ lying in $A$ have dimension $r_6(B)-r_6(U)$ and all are cycles of $A$.

The two ranks on $B$ already give its full dimension except in ten cases. For those cases we need an **upper** bound on $r_6(U)$ over the rationals. Choose $t$ middle basis vectors with independent outgoing images modulo $251$. Construct $l$ independent rational cocycles vanishing on all $t$ vectors. The $t$ independent coboundaries obtained by restriction to these coordinates are independent of these $l$ cocycles. Thus
$$
                     r_6(U)\le\dim U_5-t-l.
$$
The replay solves successive digits modulo powers of $251$ for candidate vectors, clears denominators and checks every incoming column over the integers. It checks the $t$ zero coordinates and a diagonal minor on $l$ distinct free coordinates. Sixteen vectors suffice in total. At $(m,b)=(19,0)$ one gets
$$
 r_6(U)\le3366-1272-3=2091,\qquad
 \dim\operatorname{im}\le1372-686-2777+2091=0.
$$
In every case (1) gives zero. Hence the full class restricts trivially to $A$ and vanishes.

## The seven translation comparisons

The only pairs still requiring a line-field test are given below. For each pair the two degree-five dimensions over $\mathbb F_{251}$ agree at the indicated starting degree $d_0$ and at $D$.
$$
\begin{array}{cc|rr|r}
 m&b&d_0&D&\dim H^5(I)\\\hline
 12&0&10&13&7\\
 12&1&3&12&3\\
 13&0&6&13&2\\
 13&1&3&12&2\\
 14&0&3&13&1\\
 14&1&0&12&1\\
 15&0&3&13&2
\end{array}
$$
At $d_0$ the ranks are exhaustive. At $D$ injectivity supplies the same lower bound on the dimension, so the incoming elimination can stop at equality.

We need surjectivity over the rationals. Translation to the power $D-d_0$ maps the complex of fixed frequency degree minus exterior degree $d_0-5$ to the one with this difference $D-5$. Modulo $251$ its map in degree five is surjective by the table and injectivity. Its map in degree six from $d_0+1$ to $D+1$ is injective by the same translation argument. Thus degree five of the mapping cone vanishes modulo $251$. Both adjacent cone matrices are defined over the rationals with denominators prime to $251$, so their ranks prove rational vanishing there. This proves rational surjectivity in degree five without assuming that any nonzero modular class lifts.

## The line-field test

It remains to take degree one of the line fields with coefficients in $H^5(I)\otimes M$. Filter $H^5(I)$ by the submodules generated through frequency degree $s$ for successive $s\ge0$. Each quotient is generated by its degree-$s$ vectors under translation. Indeed $e_j$ for $j\ge2$ kills them in the quotient since it lowers frequency degree. Commuting such fields through translations gives the claim. The translation strings are free through degree $D$. A relation at a higher degree between translates of the new generators and the earlier ones factors through a common translation power from degree $s$, where injectivity proves the relation already holds. By the cone comparison no $s>d_0$ contributes through $D$.

On a quotient let $G_j$ be the value of a weight-zero one-cocycle at $e_j$. The action of $e_j$ on the coefficients is denoted by $D_j$. The equation with $e_1$ shows $G_1$ is invariant, hence zero by translation on the commuting frequencies. Put $F=G_0$. Modulo a coboundary one can remove every positive translation power on the ideal generator in $F$. In fact $D_0$ acts by translation on that generator plus translation on $M$, so one cancels the highest power first. For $j\ge2$ the equation is
$$
                    D_0 G_j=D_j F+jG_{j-1}.
$$
Inductively the right hand side contains no positive translation power on the generator. A nonzero $G_j$ would produce one on the left, since its ideal degree in frequency is at most $D-j$. Thus $G_j=0$ and $D_j F=0$ for every $j\ge2$.

Test $j=2,3$ on the commuting factors alone. For a partition $w$ of $W=T-7+b$ into $L_Y=m-(T+7)/2$ positive parts, the remaining $F$ is a functional on labelled Taylor powers of total degree $D-s$. Acting by $2e_j$ on a word of total degree $D-s-j+1$ increases the power $v$ at one position by $j-1$ with coefficient
$$
                       2v+(2+w_i)j
$$
at position $i$, summed over all labelled positions. In the [transcript](mixed-fourth-count.log) these images span the target modulo $251$ in all $207$ tests, using each $0\le s\le d_0$ and each odd $15\le T\le2m-9$. This forces $F=0$ over the rationals. The line-field group therefore vanishes on every quotient in the required weight.

This proves $H^6(C)=0$. The support sequence and the translation residue give the claimed restriction at exterior count four.

Run `python3 -IB mixed-fourth-count.py | cmp - mixed-fourth-count.log` with a C++20 compiler.
