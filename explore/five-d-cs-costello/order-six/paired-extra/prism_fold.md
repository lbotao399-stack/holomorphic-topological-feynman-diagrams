# Two sign changes of the full degree-28 face on core 59

Keep the physical normalization of the [seven-vertex calculation](prism_bound.md).
This section settles the missing sign of the quadratic coefficient
and detects an interval of **positive** values of the whole face.
All 208 monomials and all three powers are included. These bounds
apply to this face alone.

## Combine after eliminating both stars

Start with the [167 exact terms](prism_lower.md) and their 41
complementary power vectors. In each of the latter perform both
star eliminations with every split and all six beta factors,
retaining the powers on the five vertices *before* inversion.
For each such list $b$, sum the signed coefficients of $F(b)$
across the 41 vectors. The three coefficients must be kept
together. This is a finite rearrangement of positive monomial
integrals with signed rational weights. There are 780 nonzero lists.

The previous criterion required **all** split pairs of an original
power vector to pass. Instead apply it to each new list. Of these,
539 pass the inversion and prism test with at most one contracted
edge. They yield 68 three-rim and 925 four-rim terms. The minimum
doubled cut margin is four, maximum doubled gap twelve and maximum
pole order three, using the same [radial sums](prism_lower.md).
The field `exact` in the [receipt](prism_fold.json) includes the
167 original terms and these additional contributions. Columns
multiply $1$ and $\pi^2$.

For the remaining 241 lists the graph is the complete graph on
five vertices missing edge $15$. The endpoints of that absent
edge can be interchanged and the other three vertices freely
permuted. This permutes both the spanning trees and the variables
of the projective logarithmic integral. Add weights on each orbit
without dividing by its size. There remain 175 nonzero groups.

## Directed estimates

For each group use the [five-vertex implementation](prism_fold.cpp)
of the [Riesz bound](../cartan/riesz_mesh.md), directly on $b$.
Here $\sum b_i=4q$, $q=15/2$, and the prefactor of the
position integral is $\prod_i\Gamma(b_i)/\Gamma(q)$.
The two pendant links used by the seven-vertex electrical heuristic
appear only in its choice of trial weights. The actual five-vertex
bound checks every split on the original matrix and takes the
better of the electrical and unbiased trials, with the same
fallback as before. Two eliminations, ten initial gamma entries
and six terminal entries have absolute logarithmic cost bounded
by $(2\cdot729+16\cdot20)65536<2^{28}$. Divide the resulting
dyadic upper bound by the cube of the lower Machin bound on $\pi$.
Write $H_b$ for this rational upper bound on $F(b)/\pi^3$.

For $s=N^2$ divide the face by $N^2$ and extend to $s=0$ by
polynomiality. Write the result as $Q(s)=A_2+sA_4+s^2A_6$.
In the order of powers $2,4,6$ the separate enclosures give
**negative, positive, negative**. For a sharper sign test at fixed
$s$, form each group's rational weight $w_b(s)$ first and add
$$
 [\min(0,w_b(s)H_b),\ \max(0,w_b(s)H_b)]
$$
to the exact part enclosed by the same Machin bounds. This
preserves the dependence of all three powers on a single integral.

## Sign theorem

The [exact computation](prism_fold.py) gives the following one-sided
integer bounds on $10^{40}Q(s)$.

| $s$ | Lower bound | Upper bound |
|---:|---:|---:|
|0| |$-74036992057924198060922295396$|
|33|$3802041275394677630944594038$| |
|71|$15787083523298724328525661383$| |
|181| |$-58040741223547601929013902474$|

By continuity there is a root in $(0,33)$ and another in $(71,181)$.
These exhaust the degree, so both are simple. In particular the
face is **positive at integer ranks 6, 7 and 8**. For $N^2\ge181$
and positive $N$ its value **and the first six rank derivatives**
are strictly negative. Indeed factor it as $A_6N^2$ times the two
monic quadratics $N^2$ minus the respective roots. All three factors
after $A_6$ are positive there, with strictly positive first and
second derivatives. The product rule proves the assertion at each
order through six. The integer range starts at 14.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B prism_fold.py | cmp - prism_fold.json
~~~
