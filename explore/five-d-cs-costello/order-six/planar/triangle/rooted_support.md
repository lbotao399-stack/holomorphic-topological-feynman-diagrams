# Rooted support through seven interior vertices

The [rooted support rule](tail_pfaffian.md#rooted-support-theorem)
is sufficient through **seven** interior vertices. Use the notation
of that theorem. A separating triangle strictly enclosing the root
is called a strict ancestor. A triangle having the root as one of
its three corners is counted in the corner column only if it is
separating.

| Interior vertices | All rooted | Elementary | Only strict ancestors, at least one | With one corner | Nonzero somewhere |
|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 0 | 0 | 1 |
| 3 | 39 | 3 | 9 | 9 | 21 |
| 5 | 1,995 | 60 | 213 | 198 | 471 |
| 7 | 118,755 | 1,687 | 6,065 | 5,580 | 13,332 |

The corner column at seven splits as $5283+189+108$ for
one, three and five strictly enclosed vertices respectively.
At these four sizes one can say more. Among the allowed cases
let $m$ be the size strictly inside the corner triangle, using
zero when there is none. Write $n=b-1$ for the number of
nonroot interior vertices.

* The base part $6a F(s,0)$ after the scalar summation of
  [formula (1)](tail_pfaffian.md#formula) is nonzero somewhere
  exactly when $m=0$.
* The replacement part from $[u]F(s,u)$ is nonzero somewhere
  exactly when the root has more than three neighbors.
* The harmonic function $H$, equal to one at the root and zero
  on the exterior, has generic differential rank $n-m$ on
  the fixed-position projective fibre.

Here and throughout, a test of nonvanishing concerns a form
at positive lengths before integration. The two parts and their
sum are tested separately.

## The upper restrictions

In the block basis in the rooted support proof, the inner
coordinates of $H$ are constant along the fibre. Indeed they
are the barycentric coordinate at the root in the separating
triangle. This gives the upper bound $n-m$ on differential rank.
If $m>0$, contracting with the compensated inner scaling kills
the base form. Only the replacement can survive. At a trivalent
root the three shares are fixed by the two mean equations and
their sum. Thus $dp=0$ and $da=0$, so the replacement vanishes.
These restrictions work at arbitrary size on regular charts.
At size one the constant matrix gives $24a$ and the differential
rank is zero.

## Independent enumeration

The [replay](rooted_support.py) peels the triangle incident to
the ordered side $(0,1)$ of a polygon with $p$ boundary vertices
in positive order. With $b$ interior vertices there are two cases.

1. For a third vertex on the boundary at $j$, $2\le j<p$, use
   the two polygons $(1,\ldots,j)$ and $(j,\ldots,p-1,0)$,
   distributing the $b$ vertices between them in all ways.
   A polygon with two vertices has just the empty filling.
2. For an interior third vertex, use the polygon with that vertex
   inserted between 0 and 1 and $b-1$ remaining interior vertices.
   Exclude any filling using the old edge $(0,1)$ since that
   would give a second copy.

The decomposition is unique, labelling each new interior vertex
and using disjoint consecutive labels in the child polygons.
To test a three-cycle, remove dual adjacencies across its sides
and flood the faces from the remaining exterior sides. The
unreached faces give exactly its interior. Skip the outer cycle
and individual faces. Finally try all interior roots on each
disk and apply the necessary conditions.

## Exact evaluations

Use the unit triangle and the prime $1000003$. Assign strictly
positive integers below $100000$ to chords in the sorted order
by the hash rule in the replay. Normalize the root total to one.
Compute the two harmonic coordinates $Y$ with the full grounded
Laplacian. Use the kernel of the following homogeneous equations
for the length tangents $z$,
$$
 \sum_j z_{ij}(Y_i-Y_j)=0\quad(i\ \text{interior}),\qquad
 \sum_j z_{\mathrm{root},j}=0 .
$$
The matrix has corank $n$ in its columns at every tested point.
The program takes the unique reduced row echelon basis of its
kernel and checks these equations. Full rank modulo the prime
also gives full rank over the rationals. The modular basis
lifts to a rational basis regular at the prime by solving with
any invertible complementary minor.

Evaluate the four quantities
$$
 4K=dM\,G\wedge dM,\qquad
 2U=dp-dM H=M\,dH,\qquad
 2V=(2a\,dp-p\,da)/2,\qquad
 \gamma=1-p^t H
$$
of the [finite formula](tail_pfaffian.md#formula), where $p$ is
now the column of shares to nonroot interior vertices. For $a$
sum the determinants of all ordered pairs of force increments
in cyclic order, differentiating only the lengths. For the
Pfaffian multiply the entries
$$
        4K_{ij}+s(2U_i+2uV_i)\wedge(2U_j+2uV_j)\pmod {u^2}
$$
over each row pairing and each ordered pairing of tangent slots.
Include the two permutation signs. At $n=6$ there are
$15\cdot90$ products. At degree $r$ in $s$ multiply by
$$
              \frac{(r+1)!}{(2r-1)!!}(2/\gamma)^r.
$$
Multiplying the constant term in $u$ by $6a$ and adding the
linear term now gives the original value multiplied by
$4^{n/2}(\gamma/2)^2\sqrt{\det M}$. This common nonzero factor
eliminates the square root before modular evaluation.

All denominators used, including grounded determinants and
the root total, are units. Matrix products of reduced residues
have inner dimension at most 21, with a reduction before every
further multiplication. Sums over pairings involve at most
1,350 reduced entries. These operations fit signed 64-bit
integers and the scalar factorial weights use arbitrary
precision. Every allowed case passes at its first integer list.
For example, at size seven the derivative rank test separates
the corner groups by ranks $5,3,1$ and gives six on the other
7,752 disks. Of these, 3,731 have trivalent root. The vanishing
claims use the upper restrictions, never a zero residue alone.

The [receipt](rooted_support.json) groups the results by
separator type, trial index, nonzero base and replacement
flags, rank and trivalence. It includes a digest of the ordered
disk and root indices, trial index, two residues and rank.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B rooted_support.py | cmp - rooted_support.json
~~~
