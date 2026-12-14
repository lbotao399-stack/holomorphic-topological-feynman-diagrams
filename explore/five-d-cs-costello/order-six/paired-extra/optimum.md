# Uniqueness of the simultaneous subtraction

The [scalar test](optimum.py) finds **one** matrix deleting 745 labels
and exactly **three** deleting 744. It does not use the interpolation
in [the vector calculation](shift.md). The scope is the same set of
9,722 paired labels and constant linear combinations of the known rank
equations.

Let $(x,y,z)=(w_0,w_3,w_5)$ and $(u,v,w)=(w_2,w_4,w_6)$ as in that
calculation. Every matrix deleting at least 744 rows has the form
$$
 (u,v,w)=(13x/6+y+r z,s z,0)
$$
on its deleted rows. The choices are

| $r$ | $s$ | Deleted | Remaining |
|---:|---:|---:|---:|
| 20 | 0 | 745 | 8,977 |
| −4 | 0 | 744 | 8,978 |
| 0 | 1 | 744 | 8,978 |
| −52 | −2 | 744 | 8,978 |

## Proof by a single scalar congruence

Reconstruct the six coefficients from trace-pair differences. For a
direction $j$ with $(j,a,b)$ cyclic in $(1,2,3)$ the weight is four
times the coefficient at opposite partner $a$ minus four times that at
$b$ before the common divisor. In both types of traces the assignment
with partners $j,a$ for the momentum and matrix labels has positive
sign. Interchanging $a,b$ reverses it. Apply the original
[paired reductions](../paired/contacts.py) and compare all even
entries with the previous list. This also reconstructs the entire
[smaller table](smaller.jsonl) at the first choice of $r,s$.

Clear denominators and remove common factors per row. The maximum
absolute input entry is 768. Omit 206 rows with zero input and nonzero
output. Use the prime $p=2147483647$, checked by trial division, and set
$$
 H=u+257v+65537w,qquad X=x+5y .
$$
Group the rows with $z\ne0$ by $(X/z,y/z)$ modulo $p$.
This gives exactly the rational input directions, since
$2\cdot768^2<p$ bounds all two-row input minors and the change from
$x$ to $X$ is invertible. Within each direction any real fit must
give a common $H/z$ in the field. Summing the individual maxima gives
492 over 242 directions. Thus a fit deleting 744 rows needs at least
252 deletions on $z=0$.

On the latter rows $X$ is always invertible. For each of the 140
arguments $y/X$ the largest single multiplicity of $H/X$ is at most
216. Therefore the fit contains two independent input directions.
Over the reals these two rows uniquely determine the first two
columns, rationally and with denominators prime to $p$. Hence their
scalar reductions must give a common line
$$
 H/X=A+B y/X .
$$
List the arguments by decreasing peak multiplicity. At each possible
first supporting point count all later matches by slope, stopping
when the sum of remaining peaks falls below 252. There are 76 lines
reaching the threshold. The maximum is 720. Thus some $z\ne0$ row
must also be deleted. Its $z$ is invertible, so the third column
likewise has rational entries with denominators prime to $p$.

For each line count the residues $(H-A X-B y)/z$ including
multiplicities. Only the [four triples](optimum.json) listed there
reach 744 in total. For each triple the code checks, **on every
eligible label**, equality of scalar modular support and the exact
three-output support of its displayed rational matrix. Every fit
reaching 744 contains two independent directions on $z=0$ and
a third direction off this plane. These three inputs force the whole
real matrix to equal that rational matrix, even if one extra row could
have been dropped. This proves uniqueness and the second tier.

[Independent detector review](../../../../notes/reviews/2026-12-13-paired.md)

~~~sh
python -B optimum.py | cmp - optimum.json
~~~
