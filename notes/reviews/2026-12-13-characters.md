# Independent character test for the ten coherent columns

The [integer calculation](verify_20261213_characters.py) checks the
ordinary conjugacy-class sums of the [marked permutation archive](../../explore/twisted-holography-N4/finiteN_k2/stable-lift/level36-explicit/coloured-inverse.txt.gz)
on every column. It uses the character formula below, independently of
the recurrence that produced the coefficients. All **1,530** irreducible
character tests passed across **263,433** classes with row marks.
[Exact counts and hashes](2026-12-13-characters.json)

## Multiplicities

In column $h=0,\ldots,9$ let $n=9+h$. The first group of nine rows
carries inverse labels and the other group of $h$ carries antifield
labels, after a common relabelling. Each cycle gives a binary necklace,
oriented in the direction of the permutation. For each distinct necklace
$w$ count its multiplicity $m_w$ and the number $r_w$ of rotations
fixing it. The permutations commuting with the given one and preserving
both labels can permute the identical cycles and rotate them separately.
The orbit under simultaneous relabelling therefore has size
$$
 \frac{9!h!}{\prod_w m_w!r_w^{m_w}}.
$$
After forgetting the marks, each cycle type with $m_i$ cycles of length
$i$ must have total population $n!/\prod_i i^{m_i}m_i!$. The program
checks this separately for every type. All stored coefficients in this
table are positive. The 15,211,619 retained word records therefore
describe exactly 3,524,041,247,227,105,530,240 indexed summands before
the pure-seed correction. Distinct summands may give the same decorated
operator and may cancel on addition.

## Trace formula

For a partition $\lambda$ of $n$ let $\chi^\lambda$ be the ordinary
irreducible character and $f^\lambda$ its dimension. Write $F_\pi$ for
the weight on a permutation in the [uncorrected coherent calculation](2026-12-13-colour-gram.md).
Let $f^{\lambda/\mu}$ count the paths removing one corner at each step
from $\lambda$ to $\mu$. The identity tested is
$$
\left(\prod_{(i,j)\in\lambda}(18+i-j)\right)
\sum_{\pi\in S_n} F_\pi\chi^\lambda(\pi)
 =
 \sum_{\substack{\mu\subseteq\lambda\\ |\mu|=9}}
 f^{\lambda/\mu} f^\mu\prod_{(i,j)\in\mu}(2+j-i).
$$
In the row and column coordinates $(i,j)$, the content is $j-i$.
Jucys–Murphy factorization gives the left product as the scalar of
the signed Gram element at eighteen. It is nonzero since $n\le18$.
The unsigned element on the nine inverse labels acts on the
$\mu$-summand by the product on the right. Successive restriction
along the symmetric groups gives the path multiplicity by branching.
Taking traces gives the equation. In the trivial representation the
mass of the weights is $10!(18-n)!/18!$, checked separately.

For a cycle type $\rho$, compute $\chi^\lambda(\rho)$ as the coefficient
of $x^{\lambda+\delta}$ in the Vandermonde alternant times the power-sum
product $\prod_{d\in\rho}\sum_i x_i^d$, where $\delta$ is the decreasing
staircase ending at zero. To remove the first factor of degree $d$,
subtract $d$ from one exponent at a time. Negative or repeated exponents
contribute zero. Sorting the rest with its sign gives the recursion in
the script. This is the alternating form of the Frobenius character
formula. Invertibility of the character table fixes every ordinary class
sum. The separate [marked endpoint checks](2026-12-13-colour-gram.md)
are necessary to distinguish the different labellings of a single
cycle type.

Run from the repository root with Python.

~~~sh
python -B notes/reviews/verify_20261213_characters.py | diff - notes/reviews/2026-12-13-characters.json
~~~
