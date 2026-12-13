# Six-wave injectivity at principal weight fifteen

Use [the translation row](README.md#relative-classes-as-integrated-symbols).
Here $n$ is the number of slots after the five translations, $w$
counts closed two-forms, and $d=n+5$. The following is an exact
vanishing result in the next degree.
$$
 H^{11}(E,\mathfrak{sl}_5)_{15}
 =H^{11}(E)_{15}=0 .
$$

## Normalized six-wave tensors

Work at $n=6$, with $x=6-w$ vector slots first, then $w=1,3,5$
closed two-forms. The total-momentum quotient injects into the
untruncated quotient with free one-form slots by the same argument
as for $n=5$. Indeed after omitting any slot the five remaining
ones already have bound at least five in the
[momentum lemma](README.md#a-momentum-vanishing-lemma).
Conserving polarizations with every five of the six momenta
independent detect this quotient. Eliminate the last momentum
and retain independent momenta on all vector slots. The
module $U$ of each unrestricted vector embeds by wedge with its
momentum into a free module, so restriction to the open set
of independent bases is injective as well.

Use momenta $p_i$ summing to zero and vector polarizations
$u_i$ with $p_i(u_i)=0$. A closed two-form is tested on
$p_i\wedge\alpha_i$. Put $\Delta=\det(p_1,\ldots,p_5)$.
After removing the translation volume the determinant exponent
is $k=(5+w)/2$. Divide the scalar evaluation by $\Delta^k$.
There are no further continuous parameters in the momenta,
since all ordered bases are related by a linear transformation.
Each of the six polarizations has the following four coordinates
written in a five-entry zero-sum array, indexed by $j\ne i$.

* For a vector take $p_j(u_i)$. The sum is zero by
  transversality and conservation.
* For a two-form write $\alpha_i=\sum_j a_j p_j$ and take
  $5a_j-\sum_{l\ne i}a_l$ for $j\ne i$. Adding a common constant
  to all coefficients or shifting $\alpha_i$ by $p_i$ makes
  no change. The array determines the polarization modulo
  these two ambiguities.

The normalized evaluation is therefore a multilinear tensor
on the six zero-sum spaces. Under a permutation $\sigma$ in
$S_x\times S_w$, the determinant changes by its sign, also
when the omitted momentum changes. Thus the tensor has character
$$
 \chi(\sigma)=\operatorname{sgn}(\sigma|_x)
                    \operatorname{sgn}(\sigma)^k.
$$
Its full possible space has dimension
$$
 \frac1{x!w!}\sum_\sigma\chi(\sigma)
       \prod_{c\text{ cycle of }\sigma}
       \bigl(\#\operatorname{Fix}(\sigma^{|c|})-2\bigr).
$$
Indeed each cycle of tensor factors gives the trace of the
return map on its first factor. Remove the excluded index and
the constant subspace to obtain the two subtractions.
This upper space does not impose the vector order restriction.

## Seven-wave test

Filter by the form count. The preserving map $Q_0$ uses just
vector commutators and vector actions on forms. In evaluating the
induced relative differential on conserving waves one may take
the full brackets. To see this, take a linear-invariant
representative of the symbol before imposing conservation.
The linear-jet terms in its differential cancel by invariance.
The constant-vector terms are the common transport, multiplication
by total momentum contracted with the translation. These vanish
after conservation. Equivalently inserting this transport alongside
the five translations gives zero. Thus evaluating the relative
boundary uses neither derivatives of a chosen momentum frame
nor a separate subtraction on each fused pair.

Put the $7-w$ vector inputs first. On slots numbered from zero
replace a pair $i<j$ of vectors of momenta $p,q$ and polarizations
$u,v$ by the vector of momentum $p+q$ and polarization
$q(u)v-p(v)u$ at the front, with sign $(-1)^{i+j}$.
For a vector and a two-form of potential polarization $\alpha$,
insert at the front of the forms the potential
$q(u)\alpha+\alpha(u)p$ at momentum $p+q$, with sign
$(-1)^{i+1}$. The latter is the Lie derivative of the
one-form, whose exterior derivative gives the required two-form.
These are the [relative bracket signs](../../even-weights/support/README.md#matrices-on-genuine-invariants).
A common sign from the translation volume is immaterial.

[The generator](six.py) takes coordinate products choosing
one index $j_i\ne i$ per slot and summing over each orbit
with the character above. They are actual members of the
upper tensor space. It makes conserving seven-wave tests over
the prime field of order 1009 with every fused basis invertible.
For each pair it computes both the normalized arrays and the
signed factor $\Delta^k$ at that fused point. [Elimination](six.cpp)
evaluates the signed orbits and computes the resulting ranks.

| $w$ | Tensor dimension | Orbit columns | Seven-wave tests | Rank |
|---:|---:|---:|---:|---:|
| 1 | 39 | 175 | 47 | 39 |
| 3 | 116 | 435 | 124 | 116 |
| 5 | 29 | 105 | 37 | 29 |

All finite-field tests lift to characteristic zero. Lift the first
six momenta independently, set the seventh by conservation and
solve the same nonzero pivot equation for each vector polarization.
Each fused determinant remains a unit modulo the prime. The
transport formulas for normalized arrays therefore reduce
from rational evaluations with no denominator divisible by
the prime. The minors show injectivity on the full upper tensor
spaces, hence also on the actual symbols. In the integer
implementation triple products of residues are at most $1008^3$.
The sum over each signed permutation group has at most 120 terms
with multiplicity at most 120. With 21 fused pairs the final
absolute bound $21\cdot120^2\cdot1008^3$ fits in a signed
64-bit integer. Rank elimination reduces after every cross product.

A cocycle at $n=6$ must have its lowest form count killed by $Q_0$,
since the only remaining part raises this count by two. This
proves relative vanishing. Lower relative degrees have already
vanished, so the linear-field filtration gives absolute vanishing too.

## Counting the actual six- and seven-wave spaces

For $n=5,6,7$, the momentum lemma leaves only exterior degree
five. Thus the dimension modulo total derivatives equals the
alternating sum of the Koszul cochain dimensions with signs
$(-1)^{5-s}$ at translation number $s$. Each term uses
$n$ further slots, of which $b$ are constant two-forms. The
$n-b$ positive letters have principal costs summing to
$15+2s+b$. Use $\operatorname{Sym}^b\Lambda^2 V$ and
$\Lambda^s V^\vee$ with the
[positive jet characters](README.md#how-to-verify-the-character-table).
Here $V$ carries lower indices. Removing the determinant exponent
$(3+w)/2$ gives the scalar multiplicity.

[The character replay](integrated.py) uses the same Weyl
average now at order 14. Indeed the negative exponent bound
$4+(n-w)+1+(3+w)/2\le13$ includes all possible vector
upper indices and at most one extra from the translation
exterior power. Five is still invertible modulo 14. To obtain
the integer value at a primitive fourteenth root, use
$z^7=-1$ and then
$z^6-z^5+z^4-z^3+z^2-z+1=0$. The replay checks the five
remaining nonconstant coefficients vanish before dividing the
constant by $14^4$. The digit bound sums the full dimensions
of all profiles before multiplying by the adjusted Weyl norm
and number of evaluations. This covers intermediate products
as well, since all powers have order at most seven, and the
smallest vector jet has dimension 70.

| $n$ | $w=1$ | $w=3$ | $w=5$ | $w=7$ | Total |
|---:|---:|---:|---:|---:|---:|
| 5 | 0 | 0 | 0 |  | 0 |
| 6 | 39 | 113 | 29 |  | 181 |
| 7 | 1294 | 6906 | 4559 | 235 | 12994 |

The three missing tensor directions at $n=6,w=3$ illustrate
why the tensor dimensions alone need not be the desired
cochain dimensions. Injectivity from degree eleven removes
181 dimensions in degree twelve. Consequently
$$
 \dim H^{12}(E,\mathfrak{sl}_5)_{15}\le12994-181=12813 .
$$

## Replay

Use a C++17 compiler and Python with the standard library.
[Boundary ranks](six.json) and [Koszul counts](integrated.json)
are reproduced by

~~~sh
g++ -std=c++17 -O3 -ftrapv six.cpp -o /tmp/curvature-six
python -B six.py /tmp/curvature-six | cmp - six.json
python -B integrated.py | cmp - integrated.json
~~~
