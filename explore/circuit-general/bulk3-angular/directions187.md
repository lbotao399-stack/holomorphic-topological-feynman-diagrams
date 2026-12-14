# A pair of exceptional lines on graph 187

[First tensor](current_187.json) · [Integral driver](path_few.py) ·
[Label classification](directions187.py) · [Counts and witnesses](directions187.json)

At the four sites $8,9,10,11$ prescribe the nonzero balanced charge
$$
       (2a,2b,t-a-b,-t-a-b).
$$
The first coefficient rank in
$1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$ is

* two at $t=0$,
* four at $t\ne0$ and $a+cb=0$,
* five elsewhere,

where the slope is the rational number
$$
 c=\frac{260159365578342984532779897000313016387141542}
          {14816362668419895102677117095684952853052769}.
$$

Every label classification below holds in every field of
characteristic zero.

## The five integrals

The symmetry exchanges $0,1$ and $3,4$ and $6,7$ and $10,11$.
The 73 conservation and symmetry equations have rank 42.
In zero-based edge-major order with the three injections
at $8,9,10$ against 11 on each edge, slot 47 is the integral
of the direct transfer under the direct dipole. This equals
$3/8$ times the bare row by the [dipole law](chain_omissions.md).
Thus five integrations remain, in slots $17,32,36,37,38$.

The minor contains 130,023 original terms. Chain integration,
star reduction at vertex 2 and collection give 967,103 scalar
terms at level nine. The [two-path contraction](matrix_product.md)
produces 100,158 plane rows with zero diagonal contribution.
The rational Euler bounds give 30 positive and 17 negative
entries of the reconstructed tensor. The remaining slot 20
vanishes since edge $2\to5$ is fixed and the direct dipole
changes sign under reflection.

## Normal form

Use as basis the bare row $K$, the response on label zero
at $(a,b,t)=(1,0,0)$, then the three responses on labels
$0,1,7$ at $(0,0,1)$. In this basis the matrix of first
readings on all labels has columns
$$
   \bigl[\, aA+bB+tT,\quad (a+cb)S,\quad
               tD+bS u\,\bigr].
$$
Here $A,B,T,S$ are rational columns of length sixteen,
$D$ is a matrix with three columns and $u$ is a nonzero
rational row of length three. The replay verifies these
identities on all three charge coordinates. The seven columns
of $[S,D,A,B,T]$ are independent.

The last four columns of the normal form have rank one at
$t=0$, since $a+cb$ and $b$ cannot vanish together there.
They have rank three on the remaining exceptional line and
rank four elsewhere. The first column adds one in all cases.
This proves the stated ranks. By conservation the full span
always contains $K$.

## Exact test on a subset

Restrict every column to the selected labels. With $K$ supplied
the necessary and sufficient condition to preserve the ranks
simultaneously is $\operatorname{rank}[S,D]=4$, by a generic
direction and then the same calculation. This is also necessary
without $K$ because supplying $K$ can only help. In the latter
case one further needs $\operatorname{rank}[S,A,B]=3$ to
handle $t=0$.

For $t=1$ reduce $[S,D,A,B,T]$ by rational row operations.
The first four columns become the identity above zeros. Denote
the remaining three columns in the lower rows by $H$. Whenever
$H(a,b,1)^{\mathsf t}$ is nonzero, the first column of the
normal form still adds one.

* If $(0,0,1)$ is a row of $H$ in reduced echelon form,
  no further test is needed.
* Otherwise the affine kernel at $t=1$ is nonempty. Unless
  $(1,c,0)$ lies in the row space of $H$, this kernel contains
  a rational point with $a+cb\ne0$. At that point the four
  last columns already span the first four coordinates, so
  the rank drops.
* The remaining four row spaces in this census all have
  $\operatorname{rank}H=2$ with unique solution $a=b=0$.
  The last three columns then span coordinates two through
  four. The first entry of the reduced $T$ must be nonzero.
  This holds in two of the four spaces.

The computation tests the 1,141 distinct row spaces reached
by subsets of size at least four. Every passing subset with
the bare value also permits incidence padding exactly when
the complement separates the four source vertices, by the
[component argument](directions181.md#ordered-insertions).
The table gives all cardinalities of interest.

| Labels | With bare | Alone | With padding |
|---:|---:|---:|---:|
| 4 | 312 | 0 | 0 |
| 5 | 1,902 | 236 | 0 |
| 6 | 5,385 | 2,330 | 0 |
| 7 | 9,524 | 6,649 | 0 |
| 8 | 11,878 | 10,192 | 1,680 |
| 9 | 11,076 | 10,419 | 3,565 |
| 10 | 7,917 | 7,747 | 3,843 |
| 11 | 4,354 | 4,327 | 2,689 |
| 12 | 1,819 | 1,817 | 1,313 |
| 13 | 560 | 560 | 451 |
| 14 | 120 | 120 | 105 |
| 15 | 16 | 16 | 15 |
| 16 | 1 | 1 | 1 |

The respective minima are attained by $0,1,3,7$ with the bare
row, $0,1,3,7,15$ alone, and $0,1,3,4,7,9,11,15$ with padding.
At every positive word length the last set attains at least
five independent rows whenever one of the charges avoids both
exceptional lines and the other charges are nonzero.

~~~sh
archive=$(mktemp -d)
python3 -B path_few.py 187 --archive "$archive" | cmp - current_187.json
python3 -B directions187.py | cmp - directions187.json
~~~
