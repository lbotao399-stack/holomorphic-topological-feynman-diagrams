# The four-spinor gauge error at determinant eleven

At a point retain the total momentum of four spinors and use the
[constrained evaluation kernel](constrained.md#through-six) $K^c$,
including the pure second rotations. Count only skew letters in
gauge cohomology. For every spatial type $\mu$ of
$H^{17}(K^c)$ modulo translations,
$$
 \boxed{\mu_1\le17,\quad \mu_3+\mu_4+\mu_5\ge20
 \quad\Longrightarrow\quad
 \mu_4\le6,\quad \mu_4+\mu_5\le11 .}
$$
The same test holds on the image of the four-to-two contact $G_0$
after subtracting one determinant from the output type. Indeed
$G_0$ adds five alternating derivatives, intertwines translations
and induces a map on gauge classes by
[the paired contact identity](constrained.md#contact-and-the-extra-tree).
Its image is a quotient modulo translations, by the
[projective splitting](triple.md#the-two-transport-images-before-projection).
In the complementary vector weight
$\lambda=(11-\mu_5,\ldots,11-\mu_1)$ the conclusion requires
$\lambda_2\ge5$ and $\lambda_1+\lambda_2\ge11$.

## The two gauge bounds

Use the exact sequence of the
[local quotient](constrained.md#the-point-modules).
The two point groups to bound are $H^{17}(K^u)$ and $H^{16}(Q)$,
where $K^u$ omits the grade restriction and the shifted $Q$ has
seventeen actual skew letters here. Taking linear types of generators
commutes with the indicated subquotients by the same splitting.

For the unrestricted kernel the
[comparison cone](ten-cone.md#the-one-axis-test) has effective degree
$q=16$. The [two-tail budget](ten-double.md#the-full-radical-calculation)
is at most $16-18=-2$, and the later families start at twenty-four.
Use the counts in [the two edges](ten-edge.md) with $20-q=4$.
This four is the parameter in those counts. The spatial test here
is at six vectors with first row at most seventeen.

* In the upper correction the omission budget satisfies
  $\beta\le 2-4+1-c=-1-c$ at shifted section degree $c$.
  The original second-line test has $c=0,1$, so is empty.
  Even in the two-line calculation $c=-1$ would force no omissions
  and nonnegative doubleton difference. Its formula gives
  $0\le d_0\le14-m$, where $2m$ is radical degree. Thus
  $m\le14<18\le w_1$ for the first radical weight $w_1$.
  There are no sections on the second line.
* For the [excessive and one-row terms](ten-extra.md#first-ends)
  let $s,r$ count two- and four-form currents and $q_c=2s+4r$.
  The number $M$ of longer paths obeys $2\le M\le5-q_c$,
  the contracting spin is at least three, and the two-line
  homotopy leaves two momentum strips. Without currents there
  are at most nineteen boxes before the strips, so the last
  three rows cannot reach twenty. Otherwise $s=1,r=0$.
  Before the three strips there are at most $2+M\le5$ exterior
  columns and one potential box. Thus $\mu_4\le6$ and
  $\mu_4+\mu_5\le2(2+M)+1\le11$.

For the local group use the [two grade tests](ten-grade.md#the-gauge-calculation)
on $17-q_c$ open letters. Root torsion would need nineteen.
On the generic fibre and on the regular stalk intersect the column
types with the prescribed second rotations. Odd open length
requires at least two local words of length three or more, and at
least seven paths, so $17-q_c\ge11$.

## The last three rows

For the two remaining families in the cone apply the
[balanced profiles](ten-cone.md#bounds-before-the-current-action)
at $q'=16$ for one positive axis and for section degree one,
and $q'=17$ for section degree zero. The initial offset gives
$q_c\le8$. The width bound $17$ allows first paired length at
most sixteen when the first selected position is zero or one.
If both first positions were omitted then $H=10$ and the same
count equation forces $\beta>0$, excluding $q'=17$ with
$\beta<0$. At $q'=16$ the negative-difference estimate rules
out $d_0<0$. For $d_0\ge0$ the second omitted output obeys
$z_1+5\le G=A-k_2+5-d_0$, with
$A=\lceil(18-2\beta+j-2n)/2\rceil$ and $j\le2+\beta$.
Thus $z_1\le10$ in this case. These are the
[paired-length bounds](vector.md#the-remaining-labels) used
by the finite calculation.

Let $v$ be a spatial partition before the currents and the
possible positive axis strip. Include the open marked words, the
exterior singleton columns and the commuting column of the
balanced calculation in $v$. At a positive axis use the source
of the Koszul isomorphism, with at most four pure singleton boxes.
Let $m=5-s-r$ minus one for a positive axis. Move the current
potential columns before the remaining horizontal strips by
commutativity of the spatial characters. There are $5-m$ strips.
Interlacing and the vertical Pieri rule give, for $m\ge3$,
$$
 \mu_3+\mu_4+\mu_5
          \le v_{m-2}+v_{m-1}+v_m+s+3r .
$$
The [enumeration](eleven-point.py) has $m\ge2$ in every nonempty
case. Thus
$$
 \mu_4\le v_{m-1}+s+r,\qquad
 \mu_4+\mu_5\le v_{m-1}+v_m+s+2r .
$$
After requiring the first bound to allow twenty, the complete
nonempty list for the cone and local group is

| Calculation | $s$ | $r$ | Types before the last three rows | Remaining upper bound on types | Fourth row at most | Last two at most |
|---|---:|---:|---:|---:|---:|---:|
| One axis | 1 | 0 | 475 | 236 | 6 | 11 |
| One axis | 2 | 0 | 13 | 13 | 6 | 10 |
| Local quotient | 3 | 0 | 3 | 3 | 6 | 9 |

This is a support bound. The eight possible complementary
weights on the quadratic row at six still require the transport
calculation.

~~~sh
python3 -IB eleven-point.py | cmp - eleven-point.log
~~~
