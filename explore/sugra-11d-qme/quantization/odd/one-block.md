# Positive-field matrices for the tangent-conic calculation

Use [the three-normal complex](one-depth.md#duality-in-the-three-normal-directions). In the matrices only, abbreviate the normal parameters $a_0,b_0,c_0$ to $a,b,c$. The cubic is
$$
 \begin{aligned}
 F&=u^2w+uv^2,\qquad
 Q= F+a w^3+bvw^2+cuw^2+z(Aw^2+Bvw+Cuw)+z^2(Lw+Pv+Ju).
 \end{aligned}
$$
Keep the $z$ weight $h$ and the additive number of [the torus test](one-fourth.md#the-remaining-pole). Write $W$ for **minus** the additive number, before the low excesses and the frame letter. Thus the nine parameters have bidegrees $(h,W)$ in three rows
$$
               (0,4),(0,3),(0,2),\quad
               (1,4),(1,3),(1,2),\quad
               (2,4),(2,3),(2,2).
$$
The following matrices and ranks are computed by [one-block.py](one-block.py), with [output here](one-block.log). The coefficient reductions are rational. The rank tests use the primes $1009,1013$ independently. Full row rank after reduction implies full row rank in characteristic zero.

## Column splitting

At ordinary degree $n$ start with homogeneous polynomials in $u,v,w,z$ modulo $z^n$. Use the [horizontal calculation](one-single.md#all-relevant-tangent-vector-fields) with $R=x^2/2+Q$. The horizontal divergence-free $y$ fields are spanned by
$$
     t\partial_i-\left(\int\partial_i t\,du\right)\partial_u,
                 \qquad i=u,v,w ,
$$
where $t$ ranges over monomials of degree $n-2$ and each integral has zero constant. Use as pivots a maximal independent subset of their variations at the origin. The scalar complements are $z^{n-j}$ times
$$
                 w^j,\quad vw^{j-1},\quad uw^{j-1},
                  \qquad 1\le j\le n.
 \tag{1}
$$
The test reading position $r=0,1,2$ in this order has bidegree $(n-j,4-r)$. The remaining columns are those of [the tangent calculation](one-tangent.md#slice-and-linear-coefficients). At cost $d=n-3$ they are the $Z$ columns in increasing $p$, followed by the $Y$ columns in increasing $p$. Their duals have bidegrees $(d-3p,-4p)$ and $(d-3p,-4p-1)$ respectively.

Here are regular representatives for the variations. Let $D=(4u\partial_u+v\partial_v-2w\partial_w)/6$ be the $y$ part of the weighted field, and $U=u\partial_v-2v\partial_w$. For $Z_{0,k}$ use $z^k Q_z+k z^{k-1}(1-D)Q$. For $Z_{1,k}$ put $t=kz^{k-1}$, zero if $k=0$, and take
$$
 \begin{aligned}
  g&=z^k Q_z+t(1-D)Q/2,\\
  Zz&=z^kR,\qquad
  Zx=x\big[-(z^k Q_z+tQ)/2+tDQ/4-x^2t/8\big],\\
  Z_y&=-tQD/2-\tfrac12\left(\int g\,du\right)\partial_u-x^2 tD/4.
 \end{aligned}
$$
Then $\operatorname{div}Z=0$, and $ZR+tR^2/2=Qg-Q_u\int g\,du/2$. For $Y_{0,k},Y_{1,k}$ use $z^k UQ,z^k F UQ$. The latter comes from a divergence-free field since $UF=0$. At the origin $FU$ represents a nonzero multiple of $R U$. Indeed if $\beta$ is the horizontal volume contracted by $U$, the contraction by the $y$ Euler field divided by three has wedge with $d_h R$ equal to $F\beta$, and its derivative is $\beta$. The same descent for $R\beta$ gives $3\beta/2$ as in the tangent calculation. This verifies the chosen last column modulo wedge boundaries.

Append (1) to the moving pivots to form the square matrix $G$ and let $K$ be the remaining variations. The final rows of $G^{-1}K$ give the required columns on ordinary tests. The replay sums the series in $-G(0)^{-1}(G-G(0))$ on $G(0)^{-1}K$ through an exactly zero remainder. The sizes are
$$
\begin{array}{c|rr|rr}
 n&\text{scalar dimension}&\text{pivots}&\text{tests}&\text{columns}\\\hline
 4&34&22&12&2\\
 5&55&40&15&3\\
 6&83&65&18&4\\
 7&119&98&21&4 .
\end{array}
$$
The ranks at the origin also verify that these scalar complements are bases. The exhaustiveness of the vector list follows from the horizontal calculation and the tangent descent. The nonexceptional pivots together with these independent vector classes remain a basis in the formal neighbourhood.

## A sharper node test

At $Q=uvw+u^3+v^3+znw^2+z^2mw$ the $Z_{0,3}$ variation joins the horizontal pivots in degree five. The replay uses $A=n,L=m$ here. There are $42$ pivots and the $Z_{1,0}$ column has entries including
$$
         3n^2/2,\qquad -42n^3+21nm/4,\qquad
                     -1890n^4+207 n^2m/2+3m^2 .
$$
The only other nonzero entry is $-2646 n^3m+693nm^2/4$. The ideal is exactly $(n,m)^2$. This uses the [four nontrivial-character equations](one-depth.md#the-height-one-test) first, so that the full ideal is the four other mixed coordinates plus $(n,m)^2$. Indeed the four linear equations in those coordinates are invertible in their respective $z$ weights, and no terms in $n,m$ alone enter them.

## Top maps

In a profile with $k$ slots the map to $k$ fields inserts one column from an ordinary slot and alternates at its cost. Multiply by every monomial in the nine parameters of the necessary bidegree. The sign for passing earlier costs is common to a source column and may be dropped. A coordinate in the polynomial output thus consists of a choice of exterior indices at each cost and a monomial. This calculates the cokernel before the translation relation, which can be imposed afterwards.

For costs $(1,2,2,3)$ the map onto four fields is surjective in all fifteen bidegrees
$$
                       10\le h\le12,\qquad 10\le W\le14 .
 \tag{2}
$$
We need a second map on the same profile. Put
$$
            I=(a,b,A,B,L,P),\qquad
            T_i=Y_{0,i},\qquad T'_3=Y_{1,0}.
$$
After setting $I=0$ all the $T$ columns are zero. In degree five the remaining two columns vanish in the first two positions of (1). In the third positions they are
$$
 \begin{array}{c|ll}
 j&Z_{0,3}&Z_{1,0}\\\hline
 1&3J&-4CJ^2/5\\
 2&3C&-13C^2J/7-12J^2c/7\\
 3&3c&-12C^3/35-1944 CJc/385\\
 4&0&-333 C^2 c/385-20Jc^2/7\\
 5&0&-28 C c^2/55 .
 \end{array}
 \tag{3}
$$
Project a three-field cochain to its values modulo $I$ on
$$
                  (T_1,T_2,T_3),\qquad (T_1,T_2,T'_3),
 \tag{4}
$$
with a quintic test left. Project a four-field cochain to the same triples with one further field of cost two, again modulo $I$. On these projections the map is (3), up to alternating signs. No incoming two-field map has a nonzero projection in (4).

Omit from the top map every source column on the triples (4), even those with coefficients in $I$. Its image is contained in the kernel of the four-field projection. For each $10\le h\le12,\ 10\le W\le15$ the ranks in [the log](one-block.log) fill this kernel. Indeed the codimensions for even $W$ are zero and for odd $W$ are $13,15,17$ at $h=10,11,12$ respectively. These coincide with the numbers of monomials in $c,C,J$ on the four projected components, also checked by enumeration.

Consequently every **regular** cycle of (3) at these weights lifts to a regular three-field cycle. Extend its coefficients using (4). The differential belongs to the indicated kernel and is cancelled by a source with zero projection. This works also with low monomials and modulo $N\cdot r+2M\cdot t$. If the projected differential is only zero modulo the projected relation, first subtract the full relation times any lift of the projected multiple in degree four, and apply the same argument to the difference. The relation has bidegree zero including its low factor, so one applies the rank test to the coefficient of each low monomial in that difference.

At $h=10$ the very same ranks hold after also omitting every source column with a quintic of $j=1$ and three fields of $p=0$, one at each of costs one, two, three. This is checked in a separate pass. It allows a lift with prescribed values on the cusp as well as (4).

For costs $(2,3,4)$ take the map onto three fields, now modulo $c$. For $h=10,11$ it is surjective for **every** $W\ge10$. In fact the direct tests modulo $c$ cover $10\le W\le13$. Modulo all three normals the maximum $W$ is the maximum over exterior terms of $4(h-h_{\rm fields})+W_{\rm fields}$, equal to $28,32$ respectively. The tests from $10$ through those maxima cover dimensions $2265,4996$ and have full rank. Thus modulo $c$ at every $W\ge14$ the cokernel is generated from lower weights by multiplication by $a,b$, of weights four and three. The assertion follows by induction.

Run `python3 -IB one-block.py | cmp - one-block.log` in this directory.
