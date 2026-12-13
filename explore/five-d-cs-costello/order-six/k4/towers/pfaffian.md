# Tetrahedral arms at every even loop order

Start with the [ordered resistance chart](../original.md) and the
[current and metric identities](../local.md). Use $k\ge1$ layers on
the first arm and $n\ge0$ on the second. The number $m=k+n$ is odd
and the graph has $m+3$ loops. The second arm is absent when $n=0$.
Order the layers on each arm from outside in, first arm before second,
then the three core chords. On each active arm write $a,b$ for the two
tail fractions, $p,q$ for their sources, and put
$$
 P=p+q,\quad M=ap+bq,\quad K=[M,P]=(a-b)[p,q],\quad S=[Y,P],
$$
where brackets denote the two by two determinant and $Y$ is the
entering current. Primes denote the second arm. The unprimed local
symbols $X_i,S_i,O_i,h_i,b_i$ have their meanings in the local
calculation. In particular $b_i=\prod_{j<i}(1-u_j)$, and the symbol
$S$ without a subscript denotes the determinant above. For resistance
$R$ and core cycle row $e$ of the first arm, put
$$
 H=eG^{-1}e^{\mathsf T},\qquad L=\frac{1}{R X_1},\qquad
 \Phi=H+\frac{L S}{K}.
$$
Use $\Psi=H'+L'S'/K'$ on the second arm, with cycle row $f$, and
$J=eG^{-1}f^{\mathsf T}$ between arms. The one-form rows $A,B$,
two-form matrix $\Omega$ and scaled Pfaffian matrix $F$ are as in
the [local calculation](../local.md).

## Reduction modulo the intermediate holomorphic forms

The local block identities hold for arbitrary depths. They use the
recursion $\delta Y_{i+1}=(1-u_i)\delta Y_i-\eta_i$ in each separate
chain of layers and the sums over earlier, intermediate and later
indices. In particular the last Pfaffian row of each arm contains
$du_i$ in every entry. This forces the last holomorphic pair to
supply the two tail differentials. As before, each intermediate pair
then contributes $u_i w_i\wedge dS_{i+1}$ with
$$
 w_i=u_iK\,dX_{i+1}+[Y_i+O_{i+1},P]du_i .
$$
No other row can supply $dS_{i+1}$, since the remaining core
dependence on this arm uses only $X_1,S_1$ and the tails.

In a product already wedged with $w_i$ we may therefore replace
$$
 d\log X_{i+1}
 \quad\text{by}\quad
 -\frac{[Y_i+O_{i+1},P]}{u_i K X_{i+1}}\,du_i .
$$
The difference is a multiple of $w_i$. The last layer has no such
variable and $d\log X_{i+1}=0$ there. With $i<j$ on the first arm,
the $d\log X_{j+1}$ term drops against $du_j$. Writing
$D_i=\sum_{t<i}u_tX_{t+1}/b_{t+1}$, the coefficient of
$du_i\wedge du_j$ becomes
$$
 H+L D_i-\frac{L X_{i+1}}{b_i}
   +\frac{L}{K b_i}\left(b_iS+K(X_{i+1}-b_iD_i)\right)=\Phi .
$$
The same computation gives $\Psi$ on the second arm. The mixed
entries become $du_i\wedge A_\alpha$ or $du_i\wedge B_\alpha$,
since each discarded term has $du_i$ twice. Cross-arm entries remain
$J\,du_i\wedge du_j$ and the core block remains $\Omega$.

Every Pfaffian monomial now contains all $m$ share differentials.
Thus $w_i$ itself contributes just $u_iK\,dX_{i+1}$ at every
intermediate layer. This argument first holds where $K$ and the
active $K'$ are nonzero. It is an identity of rational forms.
Before division the holomorphic wedge and the scaled Pfaffian have
no tail diagonal denominator. In the expressions below the $k$
copies of $K$ and $n$ copies of $K'$ also clear any divisions
from $\Phi,\Psi$ and the logarithmic coordinate changes.

## The six possible tensors

Move $du_1,\ldots,du_m$ to the front of the Pfaffian in their
original order. The permutation arranging the indices into pairs
supplies the Pfaffian sign. The same permutation arranges the one-form
slots of the product, cancelling that sign when they are reordered.
For a core pair treat its two-form as a single degree-two block in
this argument. If a mixed entry occupies core slot $\alpha$, the
remaining core pair is oriented cyclically, giving
$\Omega_\alpha=\Omega_{\beta\gamma}$ for
$(\alpha,\beta,\gamma)$ cyclic in $(0,1,2)$. With three mixed entries
their one-forms are wedged in core order. Hence every pairing
contributes with positive multiplicity in the following basis.

| Name | Tensor | First and second mixed counts $(u,v)$ |
|---|---|---|
| AO | $\sum_\alpha A_\alpha\wedge\Omega_\alpha$ | $(1,0)$ |
| BO | $\sum_\alpha B_\alpha\wedge\Omega_\alpha$ | $(0,1)$ |
| AAA | $A_0\wedge A_1\wedge A_2$ | $(3,0)$ |
| AAB | $\sum_{\rm cyclic} A_\beta\wedge A_\gamma\wedge B_\alpha$ | $(2,1)$ |
| ABB | $\sum_{\rm cyclic} A_\alpha\wedge B_\beta\wedge B_\gamma$ | $(1,2)$ |
| BBB | $B_0\wedge B_1\wedge B_2$ | $(0,3)$ |

For each row in the table, its coefficient is the sum over all
nonnegative integers $i,j,\ell$ with $2i+\ell=k-u$ and $2j+\ell=n-v$
of
$$
 \frac{k!\,n!}{2^{i+j} i!\,j!\,\ell!}
 \Phi^i\Psi^j J^\ell .
$$
Indeed a fixed term of the tensor specifies which core slots meet
which arm. Choose distinct labelled layers for these slots, pair off
$i$ first-arm pairs and $j$ second-arm pairs, and match the remaining
$\ell$ layers of each arm by a bijection. The two internal ends of
each same-arm pair can be exchanged. This accounts for every factor
in the denominator. The [replay](pfaffian.py) exposes these integers
through its function `terms(k,n)`.

On the two-arm graph let $Z=T_2z$, $R_*=T_3r$ in the
[normalized source frame](../base.md), where $z,r$ are the first
offset coordinates. Write $w=-Z/R_*$. The first-coordinate voltage
equation gives
$$
 G I_x=-e^{\mathsf T}Z-f^{\mathsf T}R_*,\qquad
 Z A+R_* B=-(G\,dI_x)^{\mathsf T}.
$$
The right side is killed by the three chord differentials already in
the holomorphic block. Moreover the first pair has total $(0,1)$
and the second has total $(0,-1)$. It follows that
$\Phi=J/w,\ \Psi=Jw$. In the product with the chord block, substitute
$B=w A$, $J=w\Phi$ and $\Psi=w^2\Phi$. Each second-arm slot then
supplies exactly one factor $w$. Each cyclic AAB and ABB sum
contributes three copies of AAA after removing those factors.
For a fixed term of AO there are $m$ choices for the mixed layer
followed by $(m-2)!!$ pairings. The AAA term has
$m(m-1)(m-2)$ choices followed by $(m-4)!!$ pairings. Here $m!!$
is the product of the positive odd integers through $m$, and the
empty product is one. Thus the residual form for $m\ge3$ is
$$
 m!!\,w^n\left(
     \Phi^{(m-1)/2}\,\mathrm{AO}
    +(m-1)\Phi^{(m-3)/2}\,\mathrm{AAA}\right).
$$
On one arm take the factor $w^n$ to be one. At $m=1$ only AO occurs.
The product rule applies on the dense open chart and polynomial
continuation applies after returning to the unabridged expression.

## Orientation and factors

The original holomorphic differentials occur in two blocks of
$m+3$, with the $m$ local currents first in each block. Putting
the arm pairs first takes $\binom m2+3m$ inversions. Leave the
Pfaffian at the front, with its ordered $du_i$ followed by its
three core differentials. Bringing the six chord differentials next
to these three crosses only pairs. Each remaining pair is already
in its internal order $dX_{i+1},dS_{i+1}$ or in terminal tail order.
To restore the chart, move the $du_i$ past the five initial core
times. All other permutations either move pairs past other slots or
preserve the order of the $du_i$. Restoring the $(m+3)/2$ Gaussian
pairings therefore gives the sign
$$
 (-1)^{\binom m2+3m+5m+(m+3)/2}=+1
$$
for every odd $m$. The universal factor is $2^{-(m+3)/2}$ before the
labelled graph conversion below.

On a depth $k$ arm, the intermediate pairs supply $K^{k-1}$ and
the core offset Jacobian supplies one more $K$. Restore the terminal
determinant and the positive metric factors to obtain
$$
 [p,q] K^k \prod_{i=1}^k h_i b_i u_i^2 X_{i+1}.
$$
Divide by the square root of the full metric determinant. At a split
terminal multiply by $-(1-u_k)/u_k$. Use the same rule independently
for any second arm. In the normalized frame the two leading factors
are $(a-b)^k$ and $(-c)^{n+1}(a'-b')^n$. Restoring the original
source frame multiplies the full kernel by $[p,q]^{m+3}$ when
$p,q$ denote the original first pair.

## Sign of the labelled chart

Use the [canonical graph order](classification.py). Start with
vertices $0,1,2,3$ and slots $01,02,03,12,13,23$. Reverse $03$
when $n=0$ and $12$ otherwise. Append the two trivalent vertices
of each layer in directed order, outside first on each arm, then
the four bivalent vertices in tail order. The chart places the
radial direction first, then $T_0,\ldots,T_4$, then the triples
$(x_i,s_i,u_i)$ in layer order and the four tails.

The cycle sign is the sign of the determinant with reduced incidence
rows first and the selected current rows last. This follows by
evaluating those rows on a positive integral cycle basis. Initially
the last three edge slots select the chord currents. The cycle sign
is then the star incidence determinant, negative on one arm and
positive on two. The initial chart sign is negative because $T_5$
moves to the front.

Suppose a layer replaces zero-based slot $t$ among $N$ old edges by
the entering lead, outgoing lead, direct path and continuing path.
The old selector, if present, now selects the entering lead. Add the
new direct selector just before the three core selectors. Grounding
at the old root instead of the new root moves across two vertices,
so gives no sign. Move the three new columns to the end, at cost
$3(N-t-1)$ inversions. Move the two new incidence rows together and
the new selector after the old rows. The pair moves with positive
sign and the selector crosses three core rows. Adding the outgoing
and continuing columns to the entering column recovers the old column.
The new diagonal block is
$$
 \begin{pmatrix}0&1&1\\1&-1&-1\\0&1&0\end{pmatrix},
$$
of determinant one. The cycle sign therefore changes by $(-1)^{N-t}$.
Grouping the three new chart variables after the old resistance costs
the same $3(N-t-1)$ inversions. The map from $(R,x,s,u)$ to
$(R(1-x-s),Rs,xR/u,xR/(1-u))$ has negative Jacobian. Hence the
chart sign changes by the same $(-1)^{N-t}$.

For a tail subdivision, both determinants have the common column
move of $N-t-1$ inversions. The map to $(R(1-a),Ra)$ has positive
Jacobian. The cycle sign has one more inversion for changing the
root and $m+3$ for moving the new incidence row past all selectors.
For two consecutive tails on the same edge use the second tail
fraction relative to the remaining length. Returning to the original
two fractions has positive Jacobian. The four subdivision factors
therefore multiply to one.

The full cycle and chart sign product is thus **positive on one arm
and negative on two arms** in this labelling. The twelve inherited
six-loop graphs have their own [original conversion](../original.md).
Their product is positive in both families.

## Replay

~~~sh
python -B pfaffian.py
~~~

The [receipt](pfaffian.json) covers all 64 ordered depth choices
through eighteen loops. Direct multiplication of the differentiated
metric at rational parameters with formal core and share differentials
checks 5,956 entries. A signed exterior Pfaffian recursion verifies
1,361 coefficients encoding 544,829,928 pairings. The substitution
into AO and AAA and the direct sign permutations are also checked
at every depth split for $m=21,37,63,101$.
