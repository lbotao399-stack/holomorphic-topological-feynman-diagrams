# Eliminating both scalar translations in the regular frame

Take $C$ from [the absolute frame bound](frame.md), with differential $D$. The two first-jet parameters are regular. We write
$$
   x=A_{0,0},\quad y=D_{0,0},\quad f=Y_{0,1},\quad
   l=Y_{1,1},\quad t=Y_{0,2},\quad c=D_{1,0},\quad v=D_{0,1}.
$$
In this calculation $x,y$ are the exterior translation letters, and $f$ denotes only the one remaining scalar constant-form coefficient. We write $F_p=f^{-p}$ for $p\ge1$ and discard regular powers. All coefficients $G$ below omit $x,y,f$. Powers of $l,t$ are nonnegative unless a condition omits these letters altogether.

There is a quotient by contractible pairs with the following independent words:
$$
 \begin{array}{c|l}
   \text{word}&\text{restriction}\\ \hline
   xF_1 lG&\text{none}\\
   xyF_1 G&\text{none}\\
   xyF_p G,\quad p\ge2& G\text{ omits }l,t .
 \end{array}                                                   \tag{1}
$$
No classes are discarded by keeping the first line. In particular its differential into the second line must be retained.

## The three operators on the coefficients

Use the [full scalar action](../../odd/regular.md#the-scalar-differential), including the terms from the vector bracket. Write $D'$ for the part omitting the two translations and $Z,W$ for minus the coefficients of $x,y$ on the left in $DG$. Thus
$$
        DG=-x ZG-y WG+D'G .
$$
Here $Z,W$ are even derivations. For $Q=A,D,Y$ one has $ZQ_{i,j}=(i+1)Q_{i+1,j}$ and $Zy=c$. For the other translation,
$$
 \begin{aligned}
   W Y_{i,j}&=(j+1)Y_{i,j+1},\\
   W A_{i,j}&=(j+1)\sum_{a=0}^i Y_{a,1}A_{i-a,j+1},\\
   W D_{i,j}&=\frac{i+1}{2(j+1)}A_{i+1,j}
     +(j+3/2)\sum_{a=0}^i Y_{a,1}D_{i-a,j+1}.
 \end{aligned}                                                 \tag{2}
$$
These are the brackets with $D_{0,0}$ on the input. In particular
$$
 \begin{aligned}
 D f&=-xl-2yt-\tfrac32 v f^2,\\
 D x&=0\pmod{\text{terms free of }x},\\
 D y\big|_{x=0}&=-\tfrac32 yv f,\qquad
 D'l\big|_{f=0}=-2ct .
 \end{aligned}                                                 \tag{3}
$$
For $Dx$, the assertion means that every term is free of $x$. For example the possible linear bracket with $x$ would require the omitted torus letter $A_{1,0}$. All identities use ordinary Taylor coefficients.

## The two quotients

Let $U$ be the subspace free of $x$. Project $DU$ to the terms $xF_{p+1}lH$ with $p\ge1$. Here $H$ omits $x,f$ but may contain $y$. At the highest pole the map is
$$
               F_p H\longmapsto p\, xF_{p+1}lH.
$$
This is a bijection of the respective monomials including weights and degree shifts. All other terms are at a lower pole. Finite downward substitution therefore gives an invertible map to the projected terms. Consequently $U\oplus DU$ is a contractible subcomplex. Its quotient retains only the $x$ column, with $l$ omitted above pole one. The elimination rule there is
$$
          x F_{p+1} lH\ \longmapsto\ \frac{x F_p}{p} ZH .
 \tag{4}
$$
This formula includes $Zy=c$. All $x$-free terms vanish in this quotient. It is enough to apply the argument in each torus-invariant component where $D^2=0$.

In the first quotient take the subspace of words $x F_pG$ free of $y,l$. Project its differential to $xyF_{p+1}tG$. The top pole map is multiplication by $-2p$ onto those monomials. The other terms are of lower pole also after (4), hence give a second contractible subcomplex by the same proof. In particular the eliminated $y$-free inputs omit $l$ even at the simple pole. The other reduction rule is
$$
 xyF_{p+1}tG\ \longmapsto\
 \frac{1}{2p}\left[
      xy F_p WG-x F_p\bigl(D'G+\tfrac32p\,vfG\bigr)
               \right],\qquad G\text{ free of }l .
 \tag{5}
$$
Apply (4) first at any joint occurrence of $l,t$ above pole one. Both rules strictly decrease the pole. The surviving words are exactly (1).

Write $\mathcal N$ for these substitutions, including deletion of all terms of nonnegative $f$ power and omission of the two sets of eliminated inputs. The induced differential is
$$
 \begin{aligned}
 D(xyF_p G)
  &=\mathcal N\!\left(xy F_p
        \bigl(D'G+\tfrac32(p+1)vf G\bigr)\right),\\
 D(xF_1 lG)
  &=-xF_1lD'G+xyF_1(lW-2tZ)G .
 \end{aligned}                                                 \tag{6}
$$
In the second line discard positive $f$ factors in the coefficient. To check it, reducing $-2xyF_2tlG$ by (4) gives $-2xF_1c tG-2xyF_1 Z(tG)$. The first term cancels the $D'l$ term from (3), and $Wl=2Zt$. In the first line the two contributions to the coefficient of $vf$ come from the $y$ ghost and the inverse $f$ power with the same sign.

## A coefficient formula for the nonlinear action

In the next formulas only, write $z,\eta$ for the spatial variables in the potential
$$
              H=\sum_{i\ge0,\ j\ge1}Y_{i,j}z^i\eta^j .
$$
For $D_{v,w}$ the potential variation before the cochain minus sign is the positive-$\eta$ part of
$$
 \frac{(3/2)_w}{(w+1)!}\ z^v\,\partial_\eta H^{w+1}.
$$
Here $(a)_w=a(a+1)\cdots(a+w-1)$ with $(a)_0=1$. For $A_{v,w}$ it is the positive-$\eta$ part of
$$
 \frac{\partial_z(z^v H^{w+1})}{w+1}+b_0\,\partial_\eta H ,
$$
where the lift recursion gives
$$
 b_0=\sum_{i=0}^w
   \frac{(3/2)_i}{2(i+1)!}\binom wi
   \int_0^\eta (H(z,\eta)-H(z,s))^i
            \partial_z\!\left(z^v H(z,s)^{w-i}\right)\,ds.
 \tag{7}
$$
Indeed integrating the term containing $b_{i+1}H_\eta$ repeatedly gives the ordered-simplex factor $(H(z,\eta)-H(z,s))^i/i!$, and the inhomogeneous term at this step has coefficient $\binom wi/(2(i+1))$. The $D$ formula follows by retaining only its boundary value at $\eta=0$ in the same recursion.

For a fast evaluation of (7) put $C_{i,j}^r=[z^i\eta^j]H^r$. The coefficient of $z^p\eta^q$ in $b_0\partial_\eta H$ is
$$
 \sum_{k=0}^w
  \frac{\binom wk (3/2)_k(1/2)_{w-k}}{2(w+1)!(k+1)}
  \sum_{\substack{i+j=p+1-v\\a+b=q}}
    \frac{b}{a+1}
    \left(v+\frac{2(w+1)i}{2(w-k)-1}\right)
       C_{i,a}^{w-k} C_{j,b}^{k+1}.
 \tag{8}
$$
In expanding the difference in (7) the $z$ derivative acts only on the indicated inner power. For the term from $z^v$ the sum at fixed $k$ is
$$
 \sum_{j=k}^w(-1)^{j-k}
       \binom wj\binom jk\frac{(3/2)_j}{2(j+1)!}
   =\binom wk\frac{(3/2)_k(1/2)_{w-k}}{2(w+1)!}.
$$
This follows by integrating the binomial identity for $(1-t)^{w-k}$ against $t^{k+1/2}(1-t)^{-1/2}/\pi$ on the unit interval. For the term differentiating the inner coefficients include the extra factor $(w-j)/(w-k)$ in that sum, differentiating a power before multiplication by the remaining power. This changes the sum by the factor $2(w+1)/(2(w-k)-1)$ when $w>k$. When $w=k$ the inner power is zero and $i=0$. The remaining factor $b/(k+1)$ comes from $H^k\partial_\eta H$ and $1/(a+1)$ from integration. This verifies the formula independently of any truncation.

## Weight bounds and filtrations

Set $E=5T-d+7+h$, and for the obstruction let $d=T+12$. If a monomial has $n$ exterior factors, $b$ of species $D$, write $V$ for the sum of all first indices, $W_0$ for the sum of the form second indices, $m$ for the sum of the exterior second indices and $L$ for signed form count. Include both translations and all inverse powers in these assignments. By the [three weights](../../odd/regular.md#the-triplet),
$$
  V=\frac{3n-2b+h-5}{2},\qquad
  W_0=\frac{2T+5-h-n+2b}{2},\qquad
  m-L=\frac{2T-5+h+n}{4}.
 \tag{9}
$$
In particular $V+W_0=T+n$. For the incoming and outgoing spaces change $(n,h)$ by $(-1,1)$ and $(1,-1)$ respectively. On a word $xy F_p G$, $G$ has $L+p$ form factors with total second index $W_0+p$, and each has index sum at least $2$ for $p=1$ and at least $3$ for $p>1$. On $x F_1 lG$, $G$ has $L$ form factors with second index sum $W_0$ and one less unit available for the first indices. These give finite bounds on the pole and on all vector costs $i+2j$ by adding twice the last equation of (9) to the total index bound.

The normalized differential never decreases $L$ and never increases $p$, counting the first row of (1) at pole one. In fact (2) and the action on ordinary letters preserve or increase form count, except that in (4),(5) the removed form factor is compensated by one pole drop. The $vf$ terms increase signed count. At fixed $L,p$, the number $b$ never decreases. All $D'$ terms there are the two-letter terms, and the tangent term in (6) adds one $D$ except when $W$ replaces a $D$ by an $A$. Hence the lexicographic filtration by $(L,-p,b)$ is valid. On the diagonal blocks the linear terms of the scalar differential suffice. The remaining substitutions are used on the off-diagonal blocks.
