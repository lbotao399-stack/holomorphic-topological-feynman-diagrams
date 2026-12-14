# Matrix-line test for two independent charge directions

Independent check of [paired directions](../../explore/circuit-general/twistor-completion/first/paired_directions.md).
For each of the 424 graphs use its formal coefficient basis of size
$r+1$, with $r=1,2,3$ in respectively 196,167,61 cases.
Clear denominators, then divide out integer content on each whole
$3$-by-$(r+1)$ matrix $B_i$ of first coefficients. With the
bare row $K$ supplied take columns
$K_0(B_i)_j-K_j(B_i)_0$ for $1\le j\le r$, giving $A_i$.
The receipt checks $K_0\ne0$. For either choice $M=A,B$, failure
for some two nonproportional charges over the specified field
means there is a nonzero column $v$ with every $M_i v$ on
one line. Indeed the charges must annihilate that line.
For three independent charges only the common kernel counts.
Each $A_i$ has full column rank and so does each vertical
stack of a pair of $B_i$.

One column is immediate. On two columns compute the univariate
greatest common divisor of every coordinate of every exterior
product $(M_i v)\wedge(M_j v)$, with $v=(1,t)^t$, testing infinity by
the degree-two terms. Every surviving finite common divisor here
has degree at most one. Three columns and two independent matrices
give the binary cubic $\det(M_i+tM_j)$. A rational zero is
equivalent to a rational defect, including the degree drop at infinity.
In all the independent R3 quotient pairs the polynomial is
irreducible, and any real cubic has a real projective zero.
Three matrices spanning two reduce to the same calculation.
For the smaller quotient ranks every triple admitting no good pair
was also checked for failure as a triple. With four columns two
matrices always fail by taking $v$ in the first kernel.

For three independent matrices the alternative calculation is
as follows. Test the line $L=M_j-t M_i$ and require $Lv=0$.
Calculations succeeding modulo $2147483629$ certify the stated
characteristic-zero exclusions.

* For three columns require $M_i$ invertible even after reduction.
  Take the greatest common divisor of $\det L$ and
  every coordinate of $(M_i a)\wedge(M_k a)$ for every exterior
  product $a$ of two rows of $L$, identified with a kernel
  column at a determinant root. Here one uses signed cofactors.
  At rank two each $a$ is proportional to a single kernel vector.
  At lower rank all vanish. Coprimality thus suffices. The leading
  coefficient of the determinant is a unit, preventing loss of
  common factors under reduction.
* For four columns take $a(t)$ equal to the signed maximal minors
  of $L$. The same exterior product has degree at most five,
  because $M_j a=t M_i a$. The degree-three vector coefficient
  $a_3$ spans the kernel of $M_i$ when nonzero. Require
  $(M_j a_3)\wedge(M_k a_3)\ne0$, which excludes infinity
  and guarantees a degree-five coordinate with unit leading
  coefficient. Again coprimality suffices, even if some lower
  rank would have made all the minors zero.

The signed cofactors matter in the three-column test.
Its vector of two-row minors is ordered by increasing index pairs.
For a $3$-vector of minors $(a_{01},a_{02},a_{12})$ the actual
kernel column is $(a_{12},-a_{02},a_{01})^t$.

The residual case has three independent $B$ but dependent $A$
of span two on R3. Form the unique relation of the $A$ up to scale.
Applied to $B$ it gives $wK$ with $w\ne0$. If $Kv=0$ the defect
is already decided by the quotient. Otherwise test the determinant
of the six equations $B_i v=\alpha w, B_j v=\beta w$
on a quotient basis pair. Any nonzero solution has $v\ne0$,
and the third vector is then collinear by the relation.
A real obstruction on the quotient persists for the raw data.

The script intersects exact label lists and compares every surviving
label tuple against the published arrays. There are fifteen rational
pairs with bare supplied. Triple counts are 456 rational, 49 real or
complex with bare, 430 rational, 44 real or complex without.
For each irreducible cubic, identify equal spans by their closure in
the sixteen labels. The 2868 discriminants have independent square
classes. As a separate divisibility check, form the product of
absolute discriminants and recurse down a balanced product tree,
reducing modulo the square of each subproduct. At a leaf $d$, divide
the residue by $d$ to obtain the product of all others modulo $d$.
Strip all common prime powers by repeated greatest common divisors.
Every remainder is nonsquare, proving independence and hence the
joint symmetric group assertion by the normal subgroups of $S_3$.
The smallest private remainder has 275 bits.

Run from this directory with

    python3 -B 2026-12-13-paired-directions.py | cmp - 2026-12-13-paired-directions.json
