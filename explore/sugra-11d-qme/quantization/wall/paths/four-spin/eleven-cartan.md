# The eleventh contact of the homogeneous four-spinor term

Use the [homogeneous representatives](eleven-free.md) at determinant
ten. Denote their four-to-two hexagon by $G(C)$, using the ordinary
three pairings on the free marks and the ordered contraction on the
rest. Let $K_0,K_2$ satisfy the [eleventh pair hypotheses](eleven-spin.md)
with $G(C)$ added to the left side of the two-spinor equation. Thus
the metric classes of the pure difference vanish from nine cycles on.
For $T$ the first wall derivative and $\pi_{11}$ projection to eleven
cyclic Lie-degree-two factors,
$$
           \pi_{11}T^{[0]}(K_0,K_2)\in\operatorname{im}d
                            \qquad (h\le7).
$$
This is conditional on an eleventh lift in those equations. The
homogeneous choice does not evaluate the contact of a particular
inhomogeneous preimage.

First apply the [paired primitive](eleven-paired.md) at five to seven.
If $d_S J$ gives that part of $G(C)$ in the indicated quotient,
replace $K_2$ by $K_2+J$. This preserves the projected class since
$\pi_{11}BJ$ is exact, where $B=T^{[0]}(0,-)$. At four the terms
with an old fourth trace retain it under $G$. The products $B_i B_j$
retain two disjoint symmetric odd matrices of lengths at least three,
including in the crossed pairing. Derivatives on each entire product
preserve these matrices by the product rule.

## Two disjoint matrices at four

In the [retained complex](eleven-spin.md#the-retained-terms) discard,
at $h=4$ also, terms with **two disjoint** intact symmetric products
of odd lengths at least three in skew Lie words. Keep one such product
alone at four. At $h\ge5$ one still suffices for exclusion. This
additional subspace is differential. Gauge splitting substitutes
Lie words. Reversal and endpoint multiplication preserve each
intact matrix, and transport distributes over its entries. The
[short trace test](two-fourths.md#a-short-trace-test) kills its
projected contact. In particular the products above can be omitted.

Here are the two checks on the proof of the eleventh pair. Write
$q$ for skew degree, $a$ for the number of cycles, $m$ for the number
of paths, $l$ for relative spinor order, $R=2a+m$ and $L=R+l$.
An intact product costs at least two units of $q-R$, including
inside a cycle since a skew matrix alone has zero trace. Two disjoint
ones on a common cycle likewise cost at least $6-2=4$.

* At fixed $a,m,l$ take the splitting differential. On each path or
  cycle filter by the span with one and then with two disjoint
  products, after the original Lie projections. In the tensor product
  retain total filtration degree zero and one. In the associated
  factors each path still has at most the five singleton first jets
  in degree one and zero cohomology in degree two. Indeed the new
  subspace starts at length three, where its skew path has Lie
  degree three. The splitting of a length-two skew path has Lie
  degree one. Permutation projections are exact. For $f=m-l\ge7$
  in degree twenty-seven at four vectors this gives, with $x\le5$
  first jets,
  $$
               2(m-x)\le21-R=21-L+l\le m-3 .
  $$
  This forces $m=7,x=5,l=0,L=17$. The remaining two paths would
  both have length three. In Lie degree one their degree-three
  cohomology is zero by the [open comparison](../README.md#the-open-paths).
  In fact at length four an intact triple with one extra letter
  projects to the commutator with that letter, still of Lie degree
  three. Thus the outgoing Lie-degree-one test is unchanged. This
  proves the high-filtration vanishing also at four.

* For the singleton contraction the excluded matrices do not use
  singleton paths as factors, so the same free exterior factor
  remains. On the subcomplex with $l=x=0$, a term removed by the new
  rule first occurs at $q=21$ and then $R=L=17$. The exclusions of
  cyclic degree at least four and higher open degree at this level
  already remove two products in distinct factors. Indeed equality
  of the cost requires an isolated length-three path or a cycle
  pairing the triple to one letter. Two products on the same path
  would cost at least five. Thus the only further possibility is a
  common length-six cycle. All other factors are minimal and there
  is at least one path since $R$ is odd. Every path is one letter
  with no first jet. The part of the splitting differential that
  splits one such path is injective. On ordered factors this follows
  from injectivity on one-letter jets of order at least two by the
  open comparison, and the distinct lengths separate the possible
  factors. Projection to the graded permutation summand preserves
  injectivity. The newly discarded subcomplex consequently has
  zero cohomology at $q=21$ here. No degree-twenty-six gauge class
  is created, and the single triple at $q=21,L=19$ remains visible.

The other vector counts and the low source contraction are unchanged.

## The two-bracket marks

For $E_2$ write the free input as $C=6\int\eta\wedge E_2$, with
$\eta$ a three-form on seven old metric currents and four vector
arguments. Transport on free coefficients gives $\nabla\eta=0$,
where $\nabla=d_X+\mathcal L_X$. Use the [Cartan identity](seven-cartan.md)
with independent three-, two-, one- and zero-forms of assigned vector
counts $4,5,6,7$ respectively. Keep its equations
$$
 \nabla\eta=\partial\omega,\qquad \nabla\omega=\partial\alpha,
 \qquad \nabla\alpha=\partial\gamma,\qquad \nabla\gamma=0
$$
until after the closed four-current calculation. All counts have
decreased by two, with unchanged parities. The [support calculation](seven-support.md)
in its ordinary-form version has exactly the same degrees. Indeed
at total degree twenty-nine remove fourteen old skew slots, four
assigned vectors and eight skew slots on the four new currents,
leaving $29-14-4-8=3$, then two, one and zero. The independent mark
has spatial size five before the two contacts, so the determinant
exponent there is still three. This retains the spatial derivative
test on the three-form row.

Now set $\omega=\alpha=\gamma=0$ and specialize $\eta$. The direct
second contact cannot consume four spinors. The pure part $U_0$ of
the tangent primitive vanishes on this specialization. Denote by
$U_0[w]$ its expression with two-form coefficient $w$ ordered first
before specialization. Write $R_{(2)}$ for the two-metric-current
part of the [first tree vector](seven-cartan.md#the-extra-tree) and
put $\omega^\#=-\iota_{R_{(2)}}\eta$. The tangent identity and the
closed four-current calculation give
$$
  G(C)=d_S U_2-4\int\omega^\#\wedge B_3,
  \qquad \pi_{11}B U_2\equiv \pi_{11}U_0[\omega^\#]\pmod d .
$$
The first equality uses the retained quotient. Smaller tree counts
have $L\le17$ with the triple excluded at equality. In the second
equality the only discrepancy is the coefficient variation of the
pure tangent primitive, as in (5) of the Cartan calculation. No
loop on $U_2$ can cut an old slot, since both spinor flags are
needed. The two-current vector is covariantly closed and contraction
is natural, hence $\nabla\omega^\#=0$.

For $E_4$ take $C=-\tfrac52\int\eta\wedge E_4$ with the one-form
on six currents. Use the [quintuple calculation](seven-rest.md#four-old-two-forms)
with counts four and five and keep the independent scalar until the
end. The support degree is $29-12-4-10=3$. The residual quintuple
has $L\le2(6+2)+1=17$ and is discarded. The discrepancy in the pure
primitive reaches at most $6+2+2=10$ cycles. Thus this change has
zero projected contact.

Finally replace $K_2$ by $K_2+U_2$ for these marks. The only explicit
additional source left at four is $-4\int\omega^\#\wedge B_3$.
The [sourced eleventh calculation](eleven-spin.md#the-remaining-paths)
gives $+\pi_{11}U_0[\omega^\#]$ for the projected contact of the
changed pair modulo boundaries. Restoring $K_2$ subtracts exactly
that expression. This proves the assertion.
