# Ten and nine metric currents at determinant ten

Use the [formal pair and contact](../spin-contact.md) at determinant order nine. Take the pure part $P$ of total degree twenty-two with $45+h$ derivatives on $h$ vector arguments and the gauge letters. Suppose $P$ is a transport cocycle in the free metric two-form $D$, the polarized fourth trace $C_4$ and the vectors, with at least one $C_4$ in each monomial. Suppose the quadratic spinor coefficient $Z$ satisfies
$$
                     d_S Z+\beta P=0\pmod{f\ge7}
$$
through seven vectors. Here $d_S$ uses the abelian spinor ideal, $\beta$ substitutes the spinor bracket, and $f=m-l$ uses Clifford degree $2m$ and spinor order $l$. For $\pi_j$ selecting exactly $j$ cyclic Lie-degree-two factors, the same pair satisfies
$$
        [\pi_{10}T(P,Z)]=[\pi_9T(P,Z)]=0
$$
through seven vectors in formal skew traces. The [lift to the pair](README.md) is a separate requirement.

## Pure currents

With $s$ two-forms and $r$ fourth traces, $h+2s+4r=22$. At $h=0$ use the [Darboux test](../cartan.md#no-vector-arguments) on the rank-four locus of $D$. For $s=11-2r$ the row $6-r$ of $(s-j,s-j,j,j,0)$ for $0\le2j\le s$ must reach $9-r$. The maxima and required lengths are
$$
  \begin{array}{c|rrrrr}
  r&1&2&3&4&5\\ \hline
  \text{maximum}&0&3&2&3&1\\
  9-r&8&7&6&5&4
  \end{array}
$$
Thus this component is zero. The argument uses one free potential before putting $D$ in Darboux coordinates.

The [point contraction](../marked-scaling.md#point-assertion) applies for $s>0$, $p<9$ additional exterior tensors and $0\le h\le2$. At $45+h$ lower indices the principal weight plus $5s$ is $90$. With $v$ vertical ghosts and $i$ vertical tensor indices the base weight is
$$
                        90+10v-10i\ge90-10p>0 .
$$
The codimension of the excluded locus is still three. For $h=2,s=8,r=1$ apply the [integrated argument](../marked-scaling.md#integrated-assertion) to the four-form slot, with eight two-forms as spectators. The weight for translation exactness is now $45+5h$. All three unconstrained potential terms have $p=1$. The successive sources have degrees one, zero and minus one. Thus the coefficient has a transport primitive. Subtract its full pair differential, including the spinor bracket. By the formal contact identity this changes both projections by boundaries.

There are now at most eight traces in $P$. Trees preserve a fourth trace. The skew loop joins two different traces or gains at most one by cutting the same trace twice. To make nine metric factors it must cut the unique fourth trace twice, in
$$
                          (h,s,r)=(4,7,1).                          \tag{1}
$$
Complete $D$ to the metric current on both representation blocks, as in the [two-spinor reduction](../spin-reduction.md#the-pure-terms). Its quadratic term $Z_D$ preserves a fourth trace in the contact. The remaining $Z'=Z-Z_D$ has source $-\beta_4P$, where the bracket is inserted only into $C_4$. After integration by parts this is one exterior triple and the other entire currents, with both spinors undifferentiated.

## The terms of highest trace count

Write $a$ for the number of closed cycles and $L=2a+m+l$. For $k\le5$ skew actions the spinor loop gives at most $a+\lfloor(m+k)/2\rfloor$ traces. Both tests ignore $L<13$. Start modulo $L<15$. Both this cutoff and the cutoff in $f$ are [compatible with the differential](../spin-reduction.md#the-two-filtrations).

At total degree twenty-three consider the possible error in $f\ge7$. In the gauge cohomology at fixed order write $x,b,c$ for the numbers of exterior singletons, triples and quintuples. The conditions are
$$
 \begin{aligned}
 21-h&=x+3b+5c+2s+4r,& m&=x+b+c,\\
 x&\le5,\quad b\le10,\quad c\le1,&
 m-l&\in\{7,9,\ldots\},\qquad 2s+2r+m+l\ge15 .
 \end{aligned}
$$
The first-jet singletons together supply one exterior column when present. Before the derivative strips the width is at most $\mathbf1_{x>0}+b+c+s+r+h$, using a closed four-form for each vector. It must reach $9+h$ if the number $s+r+h+\mathbf1_{l>0}$ of horizontal strips is below five. The [count](contact.py) gives
$$
\begin{array}{c|rr|rrr|rr|r}
 h&m&l&x&b&c&s&r&p\\\hline
 0&7&0&5&2&0&5&0&3\\
 1&8&1&5&3&0&3&0&5\\
 2&7&0&5&2&0&4&0&3
\end{array}
$$
Each has one exterior column from the singletons, $b$ further exterior columns, and at order one the spinor momentum as an additional covector. The point contraction applies in every row. The outgoing test at degree three is retained. Thus the closed error $d_S Z'+\beta_4P$ has a primitive in $f\ge7$ modulo $L<15$. Its contact is zero since $m>5$.

In this quotient remove the error and use the [singleton contraction](../spin-reduction.md#removing-the-spinor-derivatives). It interchanges one spinor momentum and one exterior singleton, preserving $L$ at its leading step. The source already has representatives without either. The resulting [list](contact.log) at $L\ge15$ is
$$
\begin{array}{c|rr|rr}
 h&b&c&s&r\\ \hline
 1&0&1&7&0\\
 1&1&0&6&1\\
 1&1&0&8&0\\
 3&1&0&7&0
\end{array}
$$
All have $l=0,f=1$. Their actual differential acts just by point transport, preserving $L$. Choosing these representatives creates no additional differential at $L=13$.

The first row has no triple source. The third could be sourced only by the removed $(2,8,1)$ term. The point contraction with one mark removes both by boundaries. The second keeps a fourth trace. The last row couples to (1). With $A$ the skew gauge ghost, integrate off the fourth trace in (1), writing it as $\int\alpha\wedge\operatorname{tr}((\partial A)^4)$. Treat its seven $D$ arguments as independent closed forms. By the [two tangent operators](../oriented.md#the-two-tangent-operators) the last spinor coefficient has a two-form $\omega$ satisfying
$$
                         d\omega+\mathcal L_X\omega=\partial\alpha .
$$
The two marked contributions have sum
$$
          d\mathcal W'_R(M_\omega)
                  +J_\omega\big(\mathcal W(R)+\mathcal W(R_S)\big).
$$
Here $\mathcal W$ is the oriented hexagon, $R,R_S$ the skew and spinor tangent operators, and $M_\omega$ the derivative on the explicit skew letters of the variation $J_\omega A$. The [total wheel identity](../oriented.md#the-primitive) makes the second term contain a symmetric fourth trace, by pairing the varied slot with its metric partner. Its projections vanish. The first term is a boundary after both projections and specialization of all seven currents. This uses the full spin trace with dimension 128.

## The last symbol

At $L=13$ keep the quotient by $f\ge7$. Use the [symbol comparison](../spin-seven.md#the-symbol-at-l9) with all singleton paths included. At fixed $L$ the only order-lowering operations are insertion of a singleton and closure of one path by a first jet. Both preserve the exterior representatives, and the source is already in them. The cycle bound is now $\lfloor(18-l)/2\rfloor$. Ten factors are excluded. Nine require $l=0$, five gauge actions and a new skew matrix paired with each path. A triple or quintuple gives a completely symmetric trace of degree four or six. Neither contributes, and a pre-existing fourth trace is also excluded.

The remaining terms have $2s+x=13$ and $2+h+2s+x=22$. Thus
$$
                        (h,x,s)=(7,5,4),(7,3,5),(7,1,6).
$$
In descending $x$ replace one singleton by a spinor momentum, summing over all positions and dividing by $x$ times the singleton insertion coefficient. Insertion recovers the given term by the Koszul identity. The primitive has $m=x-1,l=1,f=x-2<7$. Its other first-jet operation closes one remaining singleton, lowering $x$ by two, and its transport has $l=1$. Hence the three full boundaries remove the entire projected symbol in succession. Any lower terms in $L$ are invisible to both projections. This proves both claims for the same closed formal input.

Use the [replay](replay.sh) for all four counts and the Darboux inequalities.
