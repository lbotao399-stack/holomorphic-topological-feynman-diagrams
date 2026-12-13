# Independent check of the odd potential-weight obstruction calculation

I checked the [weight-two calculation](../../explore/sugra-11d-qme/curvature-coupling/weight-two/README.md)
in the translation-invariant, full-wedge holomorphic local complex.
The following gives a second proof of the relative ranks using a weight
recursion and a single exponential test on each input. It uses no
homogeneous test profiles, interpolation, or data files from the original
rank calculation.

[Newton recursion](2026-12-13-odd-current.py) ·
[Exponential tests](2026-12-13-odd-current.cpp) ·
[Minor certificates](2026-12-13-odd-current.json)

| Output | Arity | Dimension | Rank in | Rank out | Outgoing minor modulo 1229 |
|---|---:|---:|---:|---:|---:|
| scalar | 5 | 7 | 0 | 7 | 634 |
| current | 5 | 24 | 0 | 24 | 830 |
| current | 6 | 164 | 24 | 140 | 948 |

## Weight recursion

Reverse all torus weights so that a derivative covector has character
$x_i$ in direction $i$. The positive jet of Taylor order $r\ge2$
has character
$$
 U_r(x)=\left(\sum_{i=1}^5 x_i^{-1}\right)h_r(x)-h_{r-1}(x),
$$
where $h_j$ is the sum of all degree-$j$ monomials in the five
variables. The subtraction is divergence. It is surjective onto
degree $r-1$ scalar polynomials, for instance by multiplying such
a polynomial by the coordinate vector and dividing by $r+4$.

Let $F_q$ be the character of the $q$th exterior power of the
sum of these jet spaces. At each total weight only finitely many
Taylor orders enter. Taking the logarithmic derivative of the generating
product for exterior powers gives
$$
 F_0=1,\qquad
 qF_q(x)=\sum_{j=1}^q(-1)^{j-1}F_{q-j}(x)
              \sum_{r\ge2} U_r(x_1^j,\ldots,x_5^j).
$$
The script computes individual weight coefficients over the integers.
An exterior word of length $q$ has total weight at least $q$ and total
negative part at most $q$. The recurrence uses these cutoffs and
permutation symmetry only.

At character $\det^{-2}$ the target highest weights after reversal
are $\lambda=(2,2,2,2,2)$ for a scalar and $(2,2,2,2,1)$ for a current.
The latter removes the test covector using the dual fundamental
representation. For $\rho=(4,3,2,1,0)$ the multiplicity is
$$
 \sum_{\pi\in S_5}\operatorname{sgn}(\pi)\,
 [x^{\lambda+\rho-\pi\rho}]F_q(x)
$$
by the Weyl numerator formula. This gives the dimensions in the table.
Below five inputs every contraction needs two five-covector
determinants but has at most four distinct momenta and at most one
extra test covector. Decomposable transverse jets suffice here.
Indeed a polynomial linear in the vector polarization vanishing on
$p(u)=0$ is divisible by that irreducible bilinear form. This gives
exactly the divergence relation in the dual of each symmetric jet.
Opposite volume tensors can be eliminated in pairs.

## A differential test without separating Taylor orders

The columns are alternating sums of transverse pairings
$\prod_i p_{f(i)}(u_i)$ times two determinants. The first uses five
distinct momenta. The second uses five or four, appending the test
covector in the current case. The code enumerates all labelled
subsets and target maps, excludes loops and degrees less than two
in any momentum, and relabels simultaneously with the alternation
sign and the two determinant signs. It discards signed stabilizers
and includes each distinct image once. This is the ordinary
alternating sum divided by the stabilizer size. No independence or
spanning claim for these columns is needed.

Extend each relative cochain to the origin stabilizer by zero on
linear jets. Its differential also vanishes with one linear input
by invariance under the linear $\mathfrak{sl}_5$ action. Therefore
one can test using
$$
 Y_i(z)=u_i(\exp(p_i z)-1),\qquad p_i(u_i)=0.
$$
These fields vanish at the origin but retain the linear terms.
Only finitely many Taylor coefficients contribute. Equivalently
evaluate the relative differential on $Y_i$ with the linear
terms removed. Since positive jets act trivially on the output fiber,
the relative differential uses only brackets. One must take care
with the **linear action on the current** if using the full $Y_i$.

With $a=p_j(u_i)$ and $b=p_i(u_j)$, the bracket has precisely three
nonconstant exponential modes, with momenta and polarizations
$$
 (p_i+p_j,au_j-bu_i),\qquad(p_j,-au_j),\qquad(p_i,bu_i).
$$
For the sign $(-1)^{i+j}$ with zero-based indices and the bracket
placed first, the last two terms combine into
$$
 \sum_i(-1)^i\left(\sum_{j\ne i}p_j(u_i)\right)
 F(Y_0,\ldots,\widehat Y_i,\ldots,Y_q).
$$

For the current at test covector $c$, add also
$$
 -\sum_i(-1)^i c(u_i)\,
 F(Y_0,\ldots,\widehat Y_i,\ldots,Y_q)\big|_{c\leftarrow p_i}.
$$
In fact the bracket of $Y_i$ with a constant vector $v$ at zero is
$-p_i(v)u_i$. This is the action on the output of the full
origin-stabilizer cochain. With this term the full differential is
horizontal and gives the relative one. As a negative control, removing
this action raises the last computed rank from 140 to 145 on the
same 145 rows. This also tests that the sample does not force rank
140 just by its size.

All input momenta and test covectors can be lifted as ordinary integers.
Each polarization is given by an integral antisymmetric matrix times its
momentum, so transversality holds before reduction. Derivatives of the
exponential at zero give tensor powers without denominators. Consequently
the nonzero minors modulo 1229 give lower bounds in characteristic zero.
The receipt uses the listed column indices in the indicated order
and the first as many rows. The programs also check the dimensions
74 and 280 for scalar arities six and seven and 358 for current
arity seven. The first two outgoing ranks in the table equal their
domain dimensions. The last rank cannot exceed $164-24=140$ because
the second differential annihilates the first image. This proves all
three ranks exactly.

## Consequence for the detector

At potential weight one, ordinary degree seven, integrate by parts off
the unique potential. The two diagonal cochain degrees are now six
and five in the current and scalar respectively. In either diagonal
the transported differential kills undifferentiated vector letters
and uses only positive Taylor orders on the other letters. The
[origin stabilizer argument](../../explore/sugra-11d-qme/collaboration/current_complex/README.md)
acts on the latter and on the output. Its internal linear action is
null on cohomology by insertion. Thus one to four constant letters
leave no invariant cohomology. Five give a determinant spectator
and require a remaining character $\det^{-3}$ on at most one vector
and one test covector. This is impossible. With no constant letters
a positive Levi cohomology degree costs at least three slots, leaving
fewer than five positive jets. The relative table therefore proves
vanishing in both required diagonal degrees. For the triangular
differential one first removes the current by its primitive, then
the residual closed scalar. The
[density homotopy](../../explore/sugra-11d-qme/curvature-coupling/density.md)
transfers the statement to unrestricted potential fields.

For two odd-weight insertions to hit nine vectors and one potential,
their weights must both be one, their odd ordinary degrees must sum
to twelve, and their determinant exponents must sum to three. Degree
one has no strict invariant. Degree three permits only exponent zero
and has no cohomology since the only possible linear-jet scalar would
be a degree-one class of $\mathfrak{sl}_5$. At degree five it is
important to use full tree closure. The degree is homogeneous for
the tree differential, and $k-(w-1)/2$ is preserved for determinant
exponent $k$ and potential weight $w$. Thus the
[interacting rigidity theorem](../../explore/sugra-11d-qme/curvature-coupling/rigidity/README.md)
applies to the degree-five summand separately. It leaves only exponent
one in the weight-one sector. The putative partner has degree seven
and exponent two, just excluded. Varying a representative by a
zero-coupling coboundary changes this bracket by another such boundary
because both weight-one entries are closed for that differential.
The closed detector annihilates it. Single-insertion sewing and mixed
even-odd brackets have even weight.

The conclusion concerns the cohomological pairing in this local
holomorphic full-wedge complex. It assumes full tree closure over the
formal coupling, including the equations beyond the first power.
It leaves arbitrary even potential-weight changes outside the
previous source-weight conditions for a separate calculation.

Run in this directory with C++17 and Python.

~~~sh
c++ -O3 -std=c++17 -Wall -Wextra 2026-12-13-odd-current.cpp -o /tmp/odd-current
python -B 2026-12-13-odd-current.py /tmp/odd-current | cmp - 2026-12-13-odd-current.json
~~~
