# Three triangle functions before the final integral

The added edge of $K_{3,3}$ joins the two degree-four vertices.
Fix them at $0,1$, a unit distance apart. Call the third vertex
on their side $z$. The other three vertices are independent once
$z$ is fixed. This makes it possible to sum all their products
**before** the last integration.

For each positive scalar power vector $\alpha$ at denominator level
$q$, set $\beta_e=q-\alpha_e$. The
[position-space dictionary](../graphical/REPORT.md) gives
$$
 I_q(\alpha)=\frac{\prod_e\Gamma(\beta_e)}{\Gamma(q)}
 \int\frac{d^{2q}z}{\pi^q}\prod_{j=1}^3 H_q(u_j,v_j,w_j),
$$
where the three incident powers on leaf $j$ are ordered at $0,1,z$ and
$$
 H_q(u,v,w)=\int\frac{d^{2q}p}{\pi^q}
 \frac{1}{|p|^{2u}|p-1|^{2v}|p-z|^{2w}}.
$$
The added edge has unit length. Its gamma factor is retained.
[combine.py](combine.py) checks $0<\alpha_e<q$, $\sum_e\alpha_e=5q$,
and $\sum_{e\subset S}\beta_e<q(|S|-1)$ on every proper vertex subset
with at least one possible cycle. For a connected edge subset, adding
the remaining induced edges only increases that sum. Forests pass
directly, disconnected components add, and proper spanning edge sets
omit positive powers from the full total $5q$. These are precisely the
required strict Schwinger bounds. Thus all scalar integrals are finite
before forming the signed sum.

## Integer triangle powers

Write $A=|z|^2$, $B=|1-z|^2$ and
$\Delta=(1-A-B)^2-4AB=(z-\bar z)^2$ in the complex coordinate for the
plane containing the two hubs and $z$. [star.py](star.py) uses rational
coefficients in $A,B$ with only $A,B,\Delta$ in denominators. Its four
functions are $1,\log A,\log B$ and
$$
 T=H_2(1,1,1)=\frac{P_{01}-P_{10}}{z-\bar z}.
$$
Here $P$ denotes the [single-valued functions](../graphical/sv.py).
The unit triangle normalization is independently checked by the
four-dimensional single-valued integration. The derivatives follow from
$\partial_z(P_{01}-P_{10})=\log A/(z-1)-\log B/z$ and antisymmetry.
Explicitly,
$$
 \Delta\,\partial_A T=(1+B-A)T+2\log A
                 +\frac{1-A-B}{A}\log B ,
$$
with $A,B$ interchanged for the other derivative.

Let the squared distances among the three external points be $R_{ij}$
and their powers $b_i$. Gaussian integration gives the simplex formula
$$
 H_q=\frac{\Gamma(\sum b_i-q)}{\prod_i\Gamma(b_i)}
 \int_{\sum s_i=1,\ s_i>0}
 \frac{\prod_i s_i^{b_i-1}\,ds_1\,ds_2}
 {(\sum_{i<j} s_i s_j R_{ij})^{\sum b_i-q}}.
$$
Consequently $\partial_{R_{ij}}H_q=-b_i b_j H_{q+1}$
with both incident powers raised by one. At unit hub separation the
derivative with respect to the squared hub separation is
$q-\sum b_i-A\partial_A-B\partial_B$ acting on the normalized triangle.
The recurrence uses these identities in reverse whenever the smaller
triangle still converges.

Put $t=2q-u-v-w$. When $t=q-1$, invert about $z$ if $w<q-1$.
The two new hub positions have squared lengths $1/A,1/B$ and squared
separation $1/(AB)$. Thus
$$
 H_q(u,v,w;A,B)=A^{q-u-w}B^{q-v-w}H_q(u,v,t;B,A).
$$
When $t=w=q-1$, both $u,v$ are one. Inverting about 0 gives
$A^{-w}H_q(t,v,w;1/A,B/A)$. The unit triangle in this substitution
transforms by $T(1/A,B/A)=A\,T(A,B)$ by the same inversion.
After a swap the new fourth power is below $q-1$. There are then at
least two finite powers greater than one. If not all three are $q-1$,
one can lower two of them so the remaining one is below $q-1$ as well.

## The rational seed

For $u=v=w=q-1$ and $q\ge3$, inversion at $z$ leaves a two-point
integral with numerator $|p|^{2n}$, $n=q-3$. With Schwinger parameters
$L s,L(1-s)$, the shifted Gaussian center $c$ satisfies
$$
 |c|^2=\frac{s B+(1-s)A-s(1-s)}{AB}.
$$
The normalized Gaussian moment is
$$
 \sum_{j=0}^{n}\binom{n}{j}
 \frac{\Gamma(q+n)}{\Gamma(q+n-j)}L^{-j}|c|^{2(n-j)} .
$$
Integrating $L$ and then using elementary beta integrals gives
$$
 H_q(q-1,q-1,q-1)=
 \frac{(AB)^{2-q}}{\Gamma(q-1)^2}
 \sum_{j=0}^n\binom nj
 \frac{\Gamma(q+n)\Gamma(q-2-j)}{\Gamma(q+n-j)}
 \int_0^1 [s(1-s)]^j
 [s B+(1-s)A-s(1-s)]^{n-j}\,ds .
$$
The remaining polynomial integral is evaluated by the multinomial
expansion in `seed`. In particular the six-dimensional seed is $1/(AB)$.

## Summing the physical numerators

The [original graph 65 archive](../missing-core-scalar-20261209/case_065_polynomial.json.gz)
and the two [reconstructed archives](original_57_61.py) include the
series normalization. For every row, the integer coefficient is multiplied
by all ten $\Gamma(\beta_e)$ factors. Its three stars may be sorted
since their product commutes. The final common denominator includes
the original archive denominator and $\Gamma(q)$ exactly once.

| Original graph | Archive terms | Products after sorting leaves | Distinct triangles | Terms after summation |
|---:|---:|---:|---:|---:|
| 57 | 208,098 | 69,255 | 132 | 6,511 |
| 61 | 158,394 | 44,522 | 122 | 6,179 |
| 65 | 231,639 | 39,643 | 108 | 6,195 |

`combine.from_record` returns rows $[m,n,d,k,i,j,c]$ representing
$c A^m B^n\Delta^d T^k(\log A)^i(\log B)^j$ against $d^{2q}z/\pi^q$.
The [angular formula](../graphical/REPORT.md) multiplies the rows by
$$
 (-1)^{q-1}\frac{(q-1)!}{(2q-2)!}(z-\bar z)^{2q-2}
$$
against $d^2z/\pi$. The generator `combine.plane` makes this conversion
and extracts the $1/(z-\bar z)$ from each $T$. Individual rows can
have diagonal poles. Only the complete sum represents the physical
integrand.

## Independent controls

[triangle_check.py](triangle_check.py) checks every admissible triangle
through $q=7$ by its quarter-Laplacian at $z$,
$$
 A\partial_A^2+B\partial_B^2+(A+B-1)\partial_A\partial_B+
 q(\partial_A+\partial_B).
$$
For $w<q-1$ this gives $w(w+1-q)H_q(u,v,w+1)$.
At $w=q-1$ the fundamental solution gives
$-A^{-u}B^{-v}/\Gamma(q-1)$. There are 371 identities.
A separate integration using [the graphical engine](../graphical/gf.py)
checks all 31 admissible triples at $q=2,3,4$ and six more per level at
$q=5,6,7$. Two exact substitutions into the formal variables compare
the complete summed polynomial with the direct product on every
original row. [reference.py](reference.py) supplies full scalar
tables in the same conventions for testing the final plane integral.

With the two fresh archives in `/tmp`, run

```bash
python -B triangle_check.py --graphical /tmp/case_057_polynomial.json.gz /tmp/case_061_polynomial.json.gz ../missing-core-scalar-20261209/case_065_polynomial.json.gz
```
