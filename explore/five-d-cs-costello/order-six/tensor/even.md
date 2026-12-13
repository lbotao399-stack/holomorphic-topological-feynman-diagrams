# Rank bounds at every order and the marked fifth-order tensor

Use the [matching convention](README.md#1-how-to-read-the-answer).
Include all original cubic coefficients at a fixed positive-loop
placement. Strip only powers of $\sqrt\mu$ with
$\mu=\epsilon\pi\nu$, so in particular **each odd vertex retains
one factor of $N$**. In the formal defining-trace algebra, the span
of the alternating color and momentum tensors at positive resistances
has the following upper bounds. For $h\ge1$ they are
$$
 \begin{array}{c|c}
 \text{order}& \text{dimension at most}\\ \hline
 2h & 2h\lfloor (h+1)^2/4\rfloor-\lfloor(h^2+3)/12\rfloor\\
 2h+1 & h\lfloor(h+1)^2/4\rfloor .
 \end{array}
$$
They apply also to spans after integration. The bound 23 at order
six is [attained before integration](README.md#2-why-23-is-the-sharp-dimension-before-integration).
At other orders we make no assertion of sharpness.

## Rank bookkeeping

Take a connected contact with positive geometric loop number $\ell$
and $k$ anticommutator vertices. The loop number is even by the real
Gaussian parity. There are $2\ell+2$ vertices, and the four external
slots are on distinct vertices by tightness. If the assigned orders
are $j_v$, the formal order is $n=\ell+\sum_v j_v$, of parity $k$.
At order $j$ the cubic coefficient before stripping its rank powers
is a polynomial of parity $j$ and degree at most $j$, divisible by
$N$ for odd $j$. The [constant-rank proof](../zero-rank/README.md#5-why-the-cancellation-persists-at-all-orders)
gives regularity. We include the degree argument for induction here.

For any term with $r$ scalar subtractions in the inverse trace
pairing, cut those edges and insert identities at their ends. This
gives at most $1+r$ connected components. With $c$ components and
sum of ribbon genera $g$, the total number of boundary cycles of
the remaining full matrix contraction is
$$
   2c-2g+\ell-1-r.
$$
Indeed the Euler characteristic of its thickening is that of the
graph after the cuts. Identity slots contribute no edges. Every
surviving nonempty trace contains at least two original external
letters, so the number $t$ of such traces is one or two. Each empty
cycle gives $N$ and the scalar terms give $N^{-r}$. Thus the total
rank power, after including the vertex coefficients, is at most
$n+1-t$ and has parity $n+1-t$. On the original cyclic matrix
input only single traces survive. The same argument includes the
two-vertex trees, so the rank-independent detector division at each
order $n\ge2$ preserves the asserted inductive degree and parity.
The starting coefficients have orders zero and one with the stated
properties. Transposing all inputs multiplies the tensor by
$(-1)^{2\ell+2-k}=(-1)^n$ because the trace pairing is unchanged.
In particular odd orders have only reversal-odd single traces.

Here is a strengthening of the rank bookkeeping for positive-loop
graphs. Put $J=E_{11}-I/N$. The weighted contraction is regular in
$N$ even on **four** copies of $J$. To see this use the
[marked identity count](../zero-rank/README.md#counting-scalar-contractions-and-regularity).
Expand $s$ external scalar subtractions and $r$ internal ones. Eliminate
vertices incident to a marked identity, using the anticommutator
trace. A commutator hit by an identity kills the term. With
$i=1,2,3$ marked identities the three eliminations respectively
join the other slots, propagate one identity, or give $2N$.
If $d_i$ counts the eliminations, $q$ counts propagated identities
ending on nonsubtracted exterior matrices, and $m$ counts untouched
anticommutators, then
$$
 2r+s=d_1+d_2+3d_3+q,\qquad
 k=m+d_1+d_2+d_3,\qquad
 k-r-s+d_3=(k+m-s-q)/2 .
$$
A propagated identity giving a nonzero trace can end externally only
on a slot originally incident to an eliminated anticommutator.
An original commutator at this slot would still be present and would
kill it. The same restriction holds for each external scalar
subtraction. These $s+q$ slots are distinct, and their original
vertices are distinct. Consequently $s+q\le k$, sufficient for
regularity. With no external subtractions the cyclic and disjoint
two-cycle tests have $s=q=0$, giving ordinary polynomial coefficients
of both trace types.

### Even orders

As in the sixth-order calculation let $v_i$ be the vector of rank
coefficients at matching $i$. It has entries indexed by $0$ to $2h$,
using a single trace together with its reversal at the even powers,
and the paired traces at the odd powers. Put $a=\sum_i v_i$.
On the four equal inputs use
$$
 \operatorname{Tr}J^4=1-4/N+6/N^2-3/N^3,\qquad
 (\operatorname{Tr}J^2)^2=(1-1/N)^2.
$$
The coefficients of $N^{-3},N^{-1}$ are respectively
$-6a_0,12a_0-6a_2+a_1$. Their vanishing gives
$$
                   a_0=0,\qquad a_1=6a_2 .
$$

Now take the ordered colors $J,J,E_{12},E_{21}$. The constant term
vanishes graph by graph by
[the commutator test](../zero-rank/README.md#the-remaining-commutator-contractions).
Indeed equality in the count requires $m=0,\ s+q=k\le2$, leaving
at least four commutator vertices for at most two external diagonal
letters. For these inputs the three sums of a cyclic trace and
its reverse are $-2/N+2/N^2$, $1-2/N+2/N^2$, $1-2/N+2/N^2$.
Only the first double trace contributes, with value $1-1/N$.
Thus $0=2a_2-v_{1,0}-v_{1,1}$. Relabeling proves for every
difference $b=v_i-v_j$ that
$$
                       b_0+b_1=0 .
$$

### Odd orders

Use three trace differences, in the order of matchings,
$$
 \begin{split}
 K_1&=\operatorname{Tr}(0213)-\operatorname{Tr}(0312),\\
 K_2&=\operatorname{Tr}(0321)-\operatorname{Tr}(0123),\\
 K_3&=\operatorname{Tr}(0132)-\operatorname{Tr}(0231),
 \end{split}
$$
where a word indicates the product of the four input matrices in
that order. On the two-$J$ test the three values are respectively
$0,-1+2/N,-1+2/N$. The same vanishing of the constant term forces
the sum of the second and third rank-one coefficients to vanish.
Under $(01)(23)$ both of those trace differences change sign,
whereas $(02)(13)$ changes the signs of the first and third.
Applying the latter permutation and subtracting isolates the third
coefficient. Relabeling shows that **every single trace has zero
coefficient of $N^1$**. In particular the entire odd positive-loop
tensor is divisible by $N^3$.

## Counting momentum tensors

Set $u=x+y-z,\ v=x+y+z,\ w=-x+y+z$, with squares $U,V,W$ as in
[the main note](README.md). Each geometric loop contributes one degree
in the determinant variables, and all vertex factors together contribute
$\sum_v j_v$, giving degree $n$. The double transpositions act by
flipping two signs among $u,v,w$. At even order the matching-one
coefficient must be a polynomial of degree $h$ in $U,V,W$, antisymmetric
under exchange of $V,W$. At odd order the matching-one trace difference
has the character of $u$ on the double transpositions. Total degree
$2h+1$ therefore forces an odd exponent on $u$ and even exponents on
$v,w$. Exchanging slots $2,3$ negates both $K_1$ and $u$ and exchanges
$V,W$. Alternation again requires an antisymmetric degree-$h$ polynomial
after stripping $u$.

In both cases the dimension for one matching is
$$
  t_h=\#\{(i,j,k)\ge0:i+j+k=h,\ i>j\}
     =\lfloor(h+1)^2/4\rfloor
$$
by pairing exchanged monomials. At odd order the powers
$N^3,N^5,\ldots,N^{2h+1}$ give at most $h t_h$ coordinates.
At even order the cyclic average gives a fully antisymmetric
polynomial of dimension
$$
  s_h=\#\{(i,j,k)\ge0:i+j+k=h,\ i>j>k\}
     =\lfloor(h^2+3)/12\rfloor .
$$
For example, fixing the smallest exponent $k$ gives the sum of
$\lfloor(h-3k-1)/2\rfloor$ over $0\le k\le(h-3)/3$, yielding the
formula by the six residues of $h$ modulo six. The average uses
at most $2h-1$ rank coordinates, by the two sum relations. Its
complement uses at most $2h$ by the difference relation. Hence the
bound $(2h-1)s_h+2h(t_h-s_h)=2h t_h-s_h$.

## All inputs for the fifth-order marked sum

For $h=2$ the four entries can be recovered in full from the
[solved fifth-order cubic](../../order-five/README.md) and the
[lower trees and theta data](../../order-five/known_terms.json).
Take the sum of all 500 single-mark four-loop placements at order
five, divided by $a\mu^2$ with $a$ the first-order coupling. It is
$$
 \sum_{m=1}^3 K_m r_m
  \Big((N^2 A_2+N^4 A_4)(s_m^4-t_m^4)
   +(N^2 B_2+N^4 B_4)r_m^2(s_m^2-t_m^2)\Big),
$$
where $(r_m,s_m,t_m)$ run over $(u,v,w),(-v,w,u),(-w,u,v)$.
The sign choices follow by cycling labels $1,2,3$ in $K_1u$.
The exact coefficients are
$$
\begin{aligned}
 A_2&=\frac{6954037}{159667200}-\frac{750689}{170311680}\pi^2,&
 B_2&=-\frac{1033787}{239500800}+\frac{34733}{85155840}\pi^2,\\
 A_4&=-\frac{761641}{435456000}+\frac{130727}{743178240}\pi^2,&
 B_4&=-\frac{759881}{72576000}+\frac{130727}{123863040}\pi^2 .
\end{aligned}
$$

This follows by subtraction in the full local equation. In the
[coupling convention of Section 3](README.md#3-determining-the-twenty-integrated-coordinates)
the tree multipliers at pairs $(1,4),(2,3)$ are $k_4,k_2k_3$.
The theta multipliers at partitions $3,2+1,1+1+1$ are
$k_3,k_2,-N^2/4$. The replay expands all six shuffles per tree,
uses opposite parities at the two vertices so the scalar subtraction
vanishes, and checks every word against the displayed expression
after subtracting the lower terms from the differential with
coefficient $k_5$. It reproduces the originally integrated determining
value. This is an all-input consequence of the local identity and
the known detector evaluations, without a new integration of the
marked graphs.

[Replay](even.py) · [Receipt](even.json). It also verifies the color
constraints on both theta shapes for all 128 parity assignments
and counts the momentum spaces through $h=12$.

~~~sh
python -B even.py | cmp - even.json
~~~


[Independent marked-color and momentum checks](../../../../notes/reviews/2026-12-13-tensor-odd.md)
