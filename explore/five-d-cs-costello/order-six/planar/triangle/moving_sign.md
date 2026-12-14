# Sign changes after integration along a chord

For each of the thirteen irreducible classes in the
[disk correspondence](../../cartan/disk_map.md#matching-forms-with-their-signs)
choose the first member in the [partition](../../cartan/disk_map.json).
Use the representative obtained by moving all corners radially
about the centroid. Sort the eighteen chords in the order of
[the enumeration](tri.py), starting at zero.

**Theorem.** In every class one pair of strictly positive integer
length lists $n,p$ suffices for all nineteen tests below.

* The signed class density is strictly negative at $n$ and strictly
  positive at $p$.
* Integrate **any one** length over $(0,\infty)$, fixing all others.
  The resulting density is strictly negative on the other seventeen
  entries of $n$ and strictly positive on those of $p$.
* On $n+s p$, $s>0$, each of the nineteen densities changes sign
  exactly once, at a simple zero. In an integrated test, drop the
  corresponding entry of the list.

Thus even a nonnegative weighted sum of these tests, with weights
allowed to depend on the lengths and at least one strictly positive
weight at each endpoint, takes both signs. Each test can include its
own positive factor for the choice of scale. These are statements
about integrands and partial integrals. No sign for a complete period
follows from them.

## Polynomial and beta reduction

Write the oriented [disk form](README.md#disk-formula) as $f$ times
the radial volume form, contraction of the ordered length volume with
the Euler field. Use the coordinate order of that formula, including
the factor $\sigma/\pi^3$. Let $m$ be the automorphism order of the
trivalent graph for a centroid test, and use $m=1$ for the original
one-corner tests below. With $M$ the grounded Laplacian and $U=\det M$ put
$$
                         P=8\pi^3 m U^{15/2} f.
$$
It is a homogeneous polynomial of degree 27. Indeed, the
[local pole argument](../../cartan/poles.md#a-local-bound-valid-at-every-even-loop-number)
applies before combining lengths. The harmonic solution uses the
same inverse and the inserted column becomes polynomial after
multiplying the two position blocks by $M$. Horizontality excludes
any extra denominator from radial division. The radial volume has
degree 18, the disk form has degree zero and $U$ has degree six.
In fact $P$ is integral. Once the three halves in the Pfaffian
and the velocity denominator are cleared, the only divisions
are by powers of $U$ and one length. Both are primitive over the
integers by the grounded tree formula, so polynomial cancellation
over the rationals also works over the integers.

For a chord of length $x$ write $U=A+Bx$. Both $A$ and $B$ are
positive. Deleting the chord leaves every interior vertex connected
to the boundary, and the update of $M$ is nonzero of rank one.
The first assertion also follows by bypassing the deleted chord
around an incident triangle, treating the three corners as one
ground. Moreover $P$ has degree at most **five** in $x$. To see
this take $dx$ as the omitted differential. At large $x$ the
inverse of $M$ stays bounded and all harmonic coordinates stay in
the unit triangle. After multiplying the position blocks by $M$,
every ordinary column is bounded, and the inserted column is
bounded by a constant times $1+x$. The curvature entries stay
bounded. The divisor is $x U^{5/2}$ including radial division.
This gives the claimed degree by polynomiality.

Fix a scale using any other length. With $P=\sum_{k=0}^5 c_k x^k$,
$$
\begin{aligned}
 8\pi^3m\int_0^\infty f\,dx
 &=\frac{2E}{45045 A^{13/2}B^6},\\
 E&=\sum_{k=0}^5 w_k c_k A^k B^{5-k},\qquad
 w=(3465,630,280,240,384,1280).
\end{aligned}
$$
Here $2w_k/45045=\mathrm B(k+1,13/2-k)$ by substituting
$x=A u/(B(1-u))$. In the remaining lengths $A,B,c_k$ have
degrees $6,5,27-k$, so $E$ is homogeneous of degree 52.

## Evaluation by the six missing arguments

Let $C,D$ be the incidence rows of the six interior vertices and
of corners 1 and 2, respectively, with the smaller endpoint positive.
For diagonal length matrix $W$ put
$$
 M=CWC^t,\qquad V=-CWD^t,\qquad
 J=C^t\operatorname{adj}(M)V+UD^t .
$$
Use the $12$ by $18$ position matrix $F$ with two consecutive
blocks of six. The first column consists of the two columns of
$3V-M\mathbf 1_{6\times2}$ in succession for the centroid, or
the first column of $V$ followed by six zeros for a one-corner
motion. The following columns use edges $e=0,\ldots,16$ in order,
stacking the two columns of $-C_{:,e}J_{e,:}$. This follows from
$Y=M^{-1}V$ by differentiation, multiplying by $M$ and clearing
$U$ on each ordinary argument.

If $F$ has rank below twelve the result vanishes. Otherwise take
the ordered pivot indices $I$ and the ordered free indices $K$.
For each free coordinate $a$ take the kernel vector $z_a$
whose free part is $d_a$ times the corresponding unit vector,
with $d_a>0$ clearing its denominators. Numbering columns of $F$
from zero, set
$$
 H_a=\sum_{e=0}^{16}(z_a)_{e+1} C_{:,e}C_{:,e}^t,\qquad
 L_{ab}=H_a\operatorname{adj}(M)H_b-H_b\operatorname{adj}(M)H_a.
$$
Regard $L$ as a skew matrix of two-forms on the six free slots,
with value $L_{ab}$ on arguments $a,b$. Let $q$ be the coefficient
of the ordered volume in its Pfaffian. The program sums over
fifteen row pairings, fifteen argument pairings and all six
assignments of argument pairs to row pairs. Each pairing has
the sign of its concatenated indices. Then
$$
 P=\frac{\sigma\operatorname{sgn}(K,I)\det(F_I)q}
             {t_{17} U^9 \prod_a d_a}.
$$
Indeed, in the basis of kernel vectors followed by pivot unit
vectors, the position wedge uses exactly the pivot vectors.
The radial omission sign at 17 cancels the three curvature signs.
The two position blocks, eleven ordinary position arguments and
three curvature entries divide by $U^{2+11+3}$, leaving nine
powers after restoring $U^7$.

## Exact controls

The [input pairs](moving_sign_inputs.json) give $[n,p]$ in that
order. The [first replay](moving_sign.py) checks all endpoint
signs, including 468 integrated evaluations by interpolation in
$x=1,\ldots,6$. It recovers all coefficients on the thirteen
class rays before integration using $s=1,\ldots,28$.
The [second replay](moving_single.py) uses $s=1,\ldots,53$ after
integration, matching both endpoints with the first replay. In
each of the $13+234$ cases the first coefficient is negative,
the last positive and the nonzero coefficients in increasing
order have just one sign variation. Descartes' rule therefore
gives exactly one positive root, counted with multiplicity.
The [first](moving_sign.json) and [second](moving_single.json)
receipts record rational isolation intervals and digests of
all integer coefficient lists.

Separately the first replay tests the **original one-corner**
motions. It establishes simple sign changes on individual positive
rays for 23 disks. These are existence results with no claim of
exhausting the sign-changing disks. It also gives a complete test
on the common line $t_e=1+es$, $s>-1/17$. The only roots there are

| Disk | Isolating intervals or exact roots |
|---:|---|
|988|$(4/495,3/371)$ and $(3889/371,6583/628)$|
|1095|$0$ and $(66/353,89/476)$|
|1532|$(-181/3087,-18/307)$|
|1600 and 1627|$0$|

For this line use $w=1+17s$ and rescale the lengths by 17.
Each of the 52 polynomials in $w$ has as many coefficient
variations as listed roots, all simple by the same argument.
The [fan example](../../cartan/fan.md) illustrates the distinction
between individual motions and a centroid representative.

~~~sh
python3 -B moving_sign.py | cmp - moving_sign.json
python3 -B moving_single.py | cmp - moving_single.json
~~~
