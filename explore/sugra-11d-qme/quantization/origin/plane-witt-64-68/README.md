# Plane degree eleven at weights 64 and 68

For the formal Hamiltonians $L$ on the plane modulo constants, let $E=-pq$ and give a polynomial of degree $j$ weight $j-2$. At $w=64,68$,
$$
             H^{11}(L,E)_w=H^{11}(L,\mathfrak{sl}_2)_w=H^{11}(L)_w=0 .
$$
The first equality of vanishing groups uses the [Cartan injection](../plane-witt.md). For absolute cohomology the only other possible row uses [degree eight](../plane-eight.md).

## Calculation

Filter by the number $m$ of transverse inputs of $q$-degree at least two. Denote the associated cochain complex, including the shift by $m$, by $C_m$. The differential raising $m$ by one induces
$$
 H^{10}(C_{m-1})\longrightarrow H^{11}(C_m)
       \longrightarrow H^{12}(C_{m+1}).
$$
For each $w$ the following bounds refer to this sequence. The middle column bounds the kernel of the second map. The last column bounds the rank of the first map from below.
$$
\begin{array}{cc|rrr}
w&m& \dim H^{11}(C_m)\ \le & \dim\ker\ \le &
        \operatorname{rank}_{\rm in}\ \ge \\ \hline
64&2&1&0&0\\
  &3&82&3&3\\
  &4&319&16&16\\ \hline
68&2&1&0&0\\
  &3&95&3&3\\
  &4&141&6&6
\end{array}
$$
All other transverse counts vanish in degree eleven before this differential. The composite is zero, so the two bounds agree with the exact kernel dimension and image rank. The degree-eleven row is zero on the next page.

For details, write $w=2T$ and use the [position calculation](../plane-witt.md) in cochain degree $j$. Let $s$ be the number of horizontal tails and $b$ the number of independent position blocks. For the [marked target](../plane-witt-mark.md), count only the unmarked transverse inputs in $m$ and add the independent quadratic mark separately, with indicator $h=1$. Set $h=0$ otherwise. On the top moment row
$$
  \deg_u=T+s-h,\qquad
  q_0=j-1-m-b-s-h,\qquad
  D=T+1-b+2m-\binom m2-ms+d+h .
$$
Here $q_0$ is the positive Witt degree, and $D-k$ is the polynomial degree at positive Witt weight $k$. For $m=3,4$, $d$ is the total internal position degree of the [alternating blocks](../plane-witt-blocks.md). At $m=2$ there is just one pair, $d=0$, and $T+s-h$ must be even. In particular the unmarked seven-tail term at $m=2$ is absent at both weights. At $5\le m\le9$ use the ordered bound, with $d$ counting canceled pairs. Higher $m$ cannot occur since $b\ge1$ and $q_0\ge0$. The moment equations exclude $m=0,1$.

The [replay](check.py) uses the earlier position routines with enough extra tails to produce the required $u$ degree. It removes those extra positions and their edges before forming the action. It tests the positive Witt bracket at prime $251$ through weight $44$. When polynomial variables are present $D\le42$. For $q_0\ge4$ with such variables and $D\ge35$, every tested case is univariate with $D=35$ or $36$. In those cases one additional degree-five bracket class at $k=35$ can act. Direct lifting gives a nonzero boundary from that one-dimensional space in every case. All lower ranks use the [transferred operators](../plane-witt.py) through degree four. With no polynomial variables the coefficient action is zero.

## The marked map

We use the existing [one-position map](../plane-witt-mark.md#the-leading-marked-map) and [two-position map](../plane-witt-pair.md#the-two-independent-positions), including the exchange of a singleton with the mark. On chains this sends the marked piece with parameters $(s+1,q_0-1,D-m+1)$ to the unmarked piece $(s,q_0,D)$. The [transcript](check.log) records the additional image rank modulo the unmarked boundary. Each image is checked against the full boundaries of both coefficient complexes. The middle space minus the two boundary ranks and this additional rank bounds the kernel. In positive marked Witt degree we need only the indicated number of test cycles. At marked degree zero we take the entire polynomial basis.

To apply the [mapping cone comparison](../plane-witt-pair.md#detection-and-ranks) over the rationals and detect leading terms through the filtrations, the following preceding marked groups are checked to vanish. The bounds on marked tail count apply to every $b$, except where indicated.
$$
\begin{array}{cc|l}
 j&m&\text{marked tail counts}\\ \hline
 10&2&\ge3\\
 10&3&\ge1\\
 11&2&\ge7\\
 11&3&\ge3\quad (w=64:\ \text{at three tails only } b=2)\\
 11&4&\ge1
\end{array}
$$
The degree-eleven marked group at $m=2$ in this range is empty by $q_0<0$. At $w=64$, $m=3$ and two unmarked tails, the only term to detect has $b=2$. A primitive from active degree one at the same marked tail count cannot kill its image at degree two. For all other tests the full preceding range is used. These vanishings exclude a higher tail or higher active piece in a putative primitive, and apply also within each active degree to the individual position pieces and orders.

At $m=3$ the two surviving kernel bounds come entirely from a pair and a singleton. For $s=2,4$ the contributions are respectively $10-9,2-0$ at weight $64$, and $10-8,1-0$ at weight $68$. At $m=4$ only the triple and singleton contribute. At weight $64$ this gives $5$ at $s=0$ and $6+5$ at $s=1$. At weight $68$ it gives $6$ at $s=1$.

## Incoming classes

The [Euler and lifting argument](../plane-witt-incoming.md) applies to the following one-position sources in degree ten. The last two columns are the dimension per copy and the multiplicity.
$$
\begin{array}{cc|rrr|rr}
w&m&s&q_0&D&\dim&\text{copies}\\ \hline
64&2&2&4&31&1&1\\
  &2&4&2&27&2&1\\
  &3&0&5&35&1&5\\
  &3&1&4&32&1&6\\
  &3&1&4&33&1&5\\ \hline
68&2&2&4&33&2&1\\
  &2&4&2&29&1&1\\
  &3&1&4&34&1&6
\end{array}
$$
In each of these complexes all other Witt degrees vanish at the test prime, hence over the rationals. The Euler characteristic of the original finite complex is the alternating sum after contraction, fixing the rational dimension. At $m=2$ the sole possible degree-nine term is at weight $64$ with zero tails, so it cannot hit two or four tails. The degree-eleven terms have six tails and cannot receive from either source. At $m=3$ degree nine is zero, and degree eleven vanishes for at most one tail. Thus all the listed classes lift independently. The additional degree-ten two-position term at $w=64$, $m=3$, $s=0$ is unnecessary. Marked detection is injective on the listed sources by the same preceding-group test. This gives the incoming ranks used above.

Run `python3 -IB check.py | cmp - check.log` in this directory with a C++20 compiler.
