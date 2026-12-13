# Even potential weights and the zero-character vector sector

Use the field degrees and character convention of the
[odd-weight calculation](../../explore/sugra-11d-qme/curvature-coupling/weight-two/README.md).
For local cocycles of even potential weight, a bracket reaching the
three-plus-six detector must pair weight zero with weight two. Their
ordinary degrees sum to twelve and their determinant exponents to
three. Write $D,k$ for ordinary degree and exponent on the weight-zero
side. This note reduces **all $k\le0$** to one possible linear density
insertion. The reduction includes first variations in the density.
It does not assume any derivative grading of the one-loop terms.

## The kernel of strict restriction at weight zero

Work in the [density coordinates](../../explore/sugra-11d-qme/curvature-coupling/density.md)
$\rho=1-\nu$, $X=\mu/\rho$. The linear differential at weight zero
replaces $\nu$ by $\operatorname{div}X$. For arity $n\ge2$, polarize
the inputs, imposing total momentum zero. Keep momenta
$p_1,\ldots,p_{n-1}$ free and set $p_n=-\sum_{i<n}p_i$.
For each independent input the two-term complex over
$R_i=\mathbb C[p_i]$ has differential
$$
 R_i\longrightarrow R_i^5,\qquad f\longmapsto p_i f .
$$
The scalar position is the density and the five positions are the
coefficients of the vector. The only cohomology is the quotient
$M_i=R_i^5/p_iR_i$. Wedge by $p_i$ embeds this quotient in the free
module of two-forms over $R_i$, with image the kernel of wedge by
$p_i$ on two-forms. This is the Koszul exactness for five independent
variables.

Tensoring the independent complexes over $\mathbb C$ leaves
$M=\bigotimes_{i<n} M_i$. It embeds in the tensor product of the
free modules just described as the intersection of the corresponding
wedge kernels, since tensoring over a field is exact. Applying the
last differential gives $M\to M^5$ by multiplication by $p_n$.
This is injective by the embedding and $n\ge2$. Hence the only
linear cohomology is the vector-only quotient $M^5/p_n M$.
This computation is valid for the total complex by the two-column
filtration on the last slot.

The resulting module injects into polynomial evaluations on generic
conserving transverse waves. Over the fraction field this is the usual
tensor of the quotients by the individual momenta. If $t\in M^5$
vanishes on such waves, then $p_n\wedge t=0$ in the ambient free
module. The five entries of $p_n$ are coprime linear polynomials.
Thus $t=p_n f$ for a polynomial $f$ in that free module. Applying
any of the independent wedge operators gives $p_n$ times its value
on $f$, hence that value vanishes. Therefore $f\in M$.
This argument also covers two slots, when the momenta are opposite.

The kernel of restriction is consequently acyclic in arity at least
two. One may enforce polarization symmetry and the stated character
on primitives by complete reducibility at each finite polynomial
degree. The nonlinear terms of the uncoupled differential increase
arity. Removing a leading kernel term by its linear primitive thus
works inductively in the completion. If the strict class is exact,
first extend its primitive to unrestricted fields, then use this
kernel argument. Arity one is exceptional. Its undifferentiated
density integrates to a closed functional since
$Q\rho=-\operatorname{div}(\rho X)$. Derivatives of a single field
integrate to zero. Field-independent constants have zero bracket.

## Strict vector ranks

For $k=0$, the number of derivatives equals the number $n=D$ of
vector waves. There are no free indices. Opposite determinant
tensors reduce to ordinary pairings. For $2\le n\le6$, the $n$
momenta have just their conservation relation in a generic frame.
Thus row $i$ of pairings $p_j(u_i)$ varies freely subject to its
zero diagonal and zero row sum. Invariants are alternating products
with one entry per row. For a permutation with cycle lengths
$\ell_1,\ldots,\ell_b$ the trace before alternation is
$$
 \prod_{r\in\{\ell_1,\ldots,\ell_b\}_{\rm multiset}}
 \left(\sum_{j:\ell_j\mid r}\ell_j-2\right).
$$
Indeed one row in each cycle contributes the trace of the $r$th
power on that row, with its fixed diagonal and trivial summand
removed. Averaging with the sign gives dimensions $0,1,0,2,3$
at arities two through six. Polynomiality extends all generic-frame
equalities. In particular the even degrees two and four vanish.

At degree six the [integer replay](2026-12-13-even-current.py)
enumerates functions $f$ without fixed points and alternates
$\prod_i p_{f(i)}(u_i)$. For the outgoing differential it fuses
each pair $i<j$ with sign $(-1)^{i+j}$ and puts the bracket first.
The new momentum is $p_i+p_j$ and polarization
$p_j(u_i)u_j-p_i(u_j)u_i$. Exact minors from five to six and
six to seven are $779328$ and $81797096397005383680$ respectively,
of sizes one and two. Their ranks exhaust dimension three because
the differential squares to zero. Thus the degree-six cohomology
also vanishes. The [receipt](2026-12-13-even-current.json) retains
all integer pairing matrices for these minors.

~~~sh
cd notes/reviews
python -B 2026-12-13-even-current.py | cmp - 2026-12-13-even-current.json
~~~

At $k<0$, the derivative count is $D+5k$. Up to degree six, the
only even case with nonnegative count is $(D,k)=(6,-1)$.
With one derivative and six odd vectors the undifferentiated
five slots form a volume tensor. The remaining contraction is
the trace of the differentiated vector, so the strict restriction
vanishes. Its full kernel contribution, including any dependence on
$\nu$, is covered by the preceding argument.

## Consequence for brackets

For $D\ge8$ the opposite weight-two term has degree at most four
and exponent $3-k\ge3$. If $b$ of its two potential slots are
scalars $\beta'$, strict restriction has at most $4-b$ fields
and at most $3-b$ independent momenta. Rescaling the remaining
$2+b$ covector directions individually requires at least
$(2+b)(3-k)$ potential covectors. Only $2-b$ are available.
Thus the strict weight-two term is zero. For the first variation
of a weight-zero term, a possible $\nu,\beta'$ sewing still needs
a strict weight-two input with one scalar and one potential.
The same bound eliminates it. For a vector and potential sewing
the opposite variation in the potential also vanishes. Indeed,
the strict symbol is identically zero for every potential,
while every vector input in it remains divergence-free.

At $D\le6$ the weight-zero piece of a full tree cocycle is separately
closed under the uncoupled differential at each coupling power.
The exact weight-zero terms found above can be subtracted by a
full differential, including the corresponding higher-weight
changes. The bracket of this change with a closed functional is
a full boundary. In weight one that boundary comes only from the
uncoupled differential, since there are no negative potential
weights. It therefore vanishes on the cycle. When comparing
arbitrary cocycles one must account for the higher-weight changes
in the other sectors, or work with representatives in which the
exact weight-zero pieces have already been removed.

The surviving candidate at nonpositive determinant exponent is
$D=k=0$, namely the linear functional $\int\rho$ up to constants.
Its bracket inserts an undifferentiated scalar of zero momentum into
the opposite sector at degree twelve, weight two and exponent three.
The density kernel argument does not decide this insertion.
