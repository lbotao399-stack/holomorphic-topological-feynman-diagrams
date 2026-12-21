# Positive-weight vanishing through degree six on the Hamiltonian plane

Use the [formal planar complex](../../../further-twist/coherence/planar.md#exterior-chains). On the plane with coordinates $w,z$ let $\mathfrak{ham}_2$ be formal Hamiltonians modulo constants, with bracket $P_wQ_z-P_zQ_w$ where subscripts indicate derivatives. A homogeneous Hamiltonian of degree $h$ has weight $h-2$. The quadratic Hamiltonians form $\mathfrak{sl}_2$. With continuous scalar cochains in characteristic zero, for every weight $r>0$,
$$
 \boxed{\displaystyle
 H^j(\mathfrak{ham}_2,\mathfrak{sl}_2)_r
 =H^j(\mathfrak{ham}_2)_r=0,\qquad 0\le j\le6.}
$$
The four-input calculation below covers both parities of the degree in planar areas. Only the even case is needed for the [planar bracket](README.md).

## Translations

In the relative complex write $s$ for the number of translations, represented by linear Hamiltonians, and $m$ for the number of positive inputs, of polynomial degree at least three. The total degree is $j=m+s$. Filter by positive input count. In the first differential a translation differentiates a positive input. A resulting quadratic is discarded. At fixed $m$ the dual of a positive slot is the ideal $\mathfrak m_i^3$ in the two momentum coordinates of $p_i$, where $\mathfrak m_i$ is the ideal of the origin. This follows by testing on exponentials with covector $p_i$. The first differential is exterior multiplication by the two total momentum components, up to the invertible Poisson identification of translations with linear Hamiltonians. Take alternation and $\mathfrak{sl}_2$ invariants on the resulting Koszul complex. Both operations are exact in each finite weight and degree.

For $m=0$ no positive weight occurs. At $m=1$ the homogeneous positive slot has degree at least three, whereas the translation exterior powers are trivial or of degree one, so no invariant occurs. For $m\ge2$ put
$$
 L_m=\bigotimes_{\substack{0\le i<m\\\mathrm{positive\ slots}}}
                    \mathfrak m_i^3.
$$
Here the factors have separate variables. At the joint origin this module has depth at least $m$ in the polynomial ring on $2m$ coordinates. Indeed each factor has the four cubic monomials as generators with the three adjacent linear relations as a free basis of relations. Tensoring the free resolutions gives length $m$. The first total momentum component is injective by torsion-freeness. Away from the joint origin some slot has a nonzero coordinate, so that factor becomes free. Eliminating its two variables makes both total components a regular sequence there. At the origin the kernel of the second after dividing by the first would have finite length in a module of depth at least $m-1>0$. Thus it is zero.

Only $s=2$ survives. Its coefficient is $L_m$ modulo the two total components acting on $L_m$. Call a symbol balanced when the momenta sum to zero. For $m\ge3$ the map to ordinary balanced polynomials is injective. It is so off the origin by the same elimination, and at the origin the quotient has depth at least $m-2>0$. Every slot has order at least three when its momentum tends to zero, with another input restoring balance.

At $m=2$ the injection argument no longer applies. Write $[p,q]=p_wq_z-p_zq_w$. Any invariant at two slots is a multiple of $[p,q]^h$, by transitivity on frames of fixed nonzero determinant. Its weight with both translations is $2h-6$. At positive weight $h\ge4$ and
$$
 [p,q]^h=[p,p+q]\,[p,q]^{h-1}
$$
is in the total momentum ideal with coefficients **still in** $L_2$. This step uses strict positivity of the weight.

## The induced bracket differential

There is only the two-translation row at positive weight. The remaining differential $\delta$ fuses two positive inputs. On balanced symbols its value at $m+1$ momenta is
$$
 (\delta C)(p_0,\ldots,p_m)=
 \sum_{\substack{0\le i<j\le m\\\mathrm{input\ pairs}}}
 (-1)^{i+j}[p_i,p_j]\,
 C(p_i+p_j,p_{\widehat i,\widehat j}),
$$
with the other arguments in original order. To check the positive truncation, choose an alternating invariant lift of $C$. A fused term with both original degrees at most two vanishes, since the bracket has degree at most two. For one low slot $i$ the omitted terms through degree two in $p_i$ sum, up to the common position sign, to
$$
 \sum_{\substack{j\ne i\\\mathrm{input\ positions}}}
 [p_i,p_j]\left(1+p_i\cdot\partial_{p_j}\right)C(p_{\widehat i}).
$$
The first part vanishes by $[p_i,-p_i]=0$. The second is the simultaneous trace-free shear $q\mapsto[p_i,q]p_i$ acting on the invariant lift, so it vanishes before imposing balance. Hence the full formula applies. Higher filtration differentials have no other row.

At $m=3$ two momenta are free. Alternation forces the area exponent $h$ in $[p_0,p_1]^h$ to be odd. Positive weight $2h-8$ gives $h\ge5$. There is a lift, the alternating average of
$$
 [p_0,p_1]^{h-4}[p_1,p_2]^2[p_2,p_0]^2 .
$$
On four balanced momenta put $x=[p_0,p_1],y=[p_1,p_2],z=[p_2,p_0]$. The differential of this lift is
$$
 -\sum_{\substack{(x,y,z)\\\mathrm{cyclic}}}
       \big(x(y-z)^h+x^h(y-z)\big).
$$
At cubic order in $p_0$ it gives $-\binom h2 y^{h-2}xz(z-x)$ by the binomial expansion. In particular $\delta$ is injective at three inputs.

## Four inputs are detected at cubic order

Let $C$ be closed at $m=4$ and write
$$
 B(v;p,q)=C(v,p,q,-v-p-q).
$$
Use $B_i$ for its part homogeneous of degree $i$ in $v$. Suppose $B_i=0$ through $i=h$ for some $h\ge3$. Evaluate $\delta C$ at
$$
 (u,v,p,q,-u-v-p-q)
$$
and take bidegree $(3,h)$ in $(u,v)$. Every bracket except the first pair leaves at least one of these slots unmerged, so vanishes at that bidegree by the hypothesis and alternation. The remaining equation is
$$
 [u,v]\,\big(B_{h+1}(u+v;p,q)\big)_{(2,h-1)}=0 .
$$
Cancel the determinant in the polynomial ring **before** setting $v=u$. This gives $\binom{h+1}2 B_{h+1}(u;p,q)=0$. Induction proves that a closed four-input symbol with vanishing cubic part is zero.

Let $D$ be its homogeneous degree in areas. The total ordinary momentum degree is $2D=r+10$, hence $D\ge6$ for a nonzero invariant. On the open set $[p,q]\ne0$ put
$$
 X=[v,p],\qquad Y=[v,q],\qquad Z=-X-Y .
$$
The three determinants $[p,q],X,Y$ determine the frame up to $SL_2$. Cubic homogeneity in $v$ and total homogeneity give $B_3=[p,q]^{D-3}$ times a cubic in $X,Y,Z$. Permuting the last three inputs permutes these variables at cubic order and multiplies $[p,q]$ by the permutation sign. The corrections to the hard frame are of higher order, since all lower soft terms vanish.

For **even** $D$ the cubic is symmetric. Since $X+Y+Z=0$ it is a multiple of $XYZ$. The preceding boundary at $h=D-1$ realizes a nonzero multiple, using $xz(z-x)=-XYZ$. Subtracting the matching boundary proves exactness by cubic detection.

## The odd-degree obstruction to closure

For **odd** $D\ge7$ the cubic is alternating. Its only candidate up to scale is
$$
 G_v(p,q)=[p,q]^n(X-Y)(Y-Z)(Z-X),\qquad n=D-3 .
$$
Assume $B_3=G$. Extract bidegree $(3,3)$ of the same five-input closure equation. In the planar coordinate frame use $u=(a,b),v=(c,d)$, where the letters are scalar coordinates. On a polynomial $F$ of this bidegree apply the antisymmetric coefficient functional
$$
 \mathcal P(F)=
 \sum_{\substack{0\le i\le3\\\mathrm{cubic\ coefficients}}}
 \frac{(-1)^i}{\binom3i}
 [a^{3-i}b^i c^i d^{3-i}]\,F .
$$
The square brackets here extract the indicated monomial.

* A bracket between two of the last three inputs leaves $u,v$ and two opposite momenta at $u=v=0$. Every area then vanishes. The retained four-slot expression starts at total soft degree at least $D>6$. Indeed the balanced invariant is polynomial in the three pair determinants. The frame description gives at most powers of $[p,q]$ in the denominator, and on $[p,q]=0$ the other two determinants can take arbitrary values. Thus any such denominator cancels.
* The bracket between $u,v$ gives $-[u,v] B_4(u+v;p,q)$ at total degree six. Its projection is zero. Only the quartic $(a+c)^2(b+d)^2$ can contribute, and after multiplication by $ad-bc$ the four coefficients are $1,3,-3,-1$.
* Fusing either soft input with the balancing slot leaves degree at most one in the fused soft momentum. The other mixed brackets give $-S(u,v)+S(v,u)$, taking the required bidegree, where
$$
 S(u,v)=[u,p]G_v(p+u,q)+[u,q]G_v(p,q+u).
$$

At $p=(1,0),q=(0,1)$ the shifts replace $X=-d$ or $Y=c$ by its sum with $bc-ad$, and the determinant powers become $(1+a)^n$ or $(1+b)^n$. Keeping the quadratic terms after the outside factors $-b,a$ gives the four ordered coefficients of $S$
$$
 \left(-3,\ \frac32(n+1)(n+6),\
        -\frac32(n+1)(n+6),\ 3\right).
$$
Consequently $\mathcal P(S)=-(n+3)(n+4)$, and closure would give $2(n+3)(n+4)=0$. This excludes the cubic. Cubic detection proves vanishing at odd $D$.

## Absolute cohomology and checks

These rows exhaust the relative complex through degree six. For the absolute complex filter by the number of inputs outside $\mathfrak{sl}_2$. At each weight and cochain degree the coefficient modules are finite-dimensional. The $\mathfrak{sl}_2$ cohomology of each is its invariant part times the trivial-coefficient cohomology in degrees zero and three, by complete reducibility, the two Whitehead lemmas and top-degree duality. On these columns the next differential is the relative one. The second page therefore vanishes through total degree six at positive weight, giving the asserted absolute result.

The [replay](vanishing.py) expands the soft calculations symbolically. For an independent [finite check](vanishing.log) it also takes $6\le D\le24$. On $t=(y,z,x,0)$ a permutation of the four momenta induces the same permutation up to common translation and multiplication by the permutation sign, as follows on the adjacent exchanges. Thus the balanced alternating polynomials are symmetric in centered $t$ for odd $D$ and Vandermonde times symmetric for even $D$. The program imposes the three low Taylor orders and evaluates the bracket at 48 integer configurations with rational elimination. The surviving dimensions alternate between one and zero. The uniform proof above does not use these ranks.

~~~sh
python3 -IB vanishing.py | cmp - vanishing.log
~~~
