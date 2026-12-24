# The width-ten test at seven vectors

Let $\mathfrak n$ be the strict divergence-free jets of Taylor
orders at least two and let $\lambda$ be the signed highest weight.
The [seven-vector test](seven-three.md) extends by one column:
$$
 H^7(\mathfrak n)_\lambda=0,\qquad
 \lambda_1=10,\quad \lambda_2\ge6,\quad \lambda_3=4.
$$
Indeed, the first three entries cost at least twenty positive boxes.
Seven quadratic fields supply at most fourteen.

On marking one argument, the remaining weight $\nu$ satisfies
$6\le\nu_1\le11$, $\nu_2\ge4$. For $\nu_2\ge5$ the
[six-vector calculation](../spin-ten/upper/#six-vectors) applies
above excess six. For $\nu_2=4$ only the new case $\nu_1=11$
remains. Mark again there. The unmarked fifth weight $\mu$ satisfies
$4\le\mu_1\le12$. In addition to the earlier list the only
possible higher type is $(12,1,-1,-1,-1)$ at excess ten.
In particular the other candidate $(12,-1,-1,-1,-2)$ is removed
by the direct bracket of rank two.

Use the [same marked maps](seven-three.md#higher-unmarked-rows)
on the higher fifth cohomology. The [replay](seven-three.py)
retains marked orders through $13-\mu_5$, covering the bound
$\nu_1+1-\mu_5$. It reconstructs the quadratic products over
the rationals and checks their reduction modulo $1009$.
The four omitted product tests in the [log](ten-width.log)
are discarded only on the output. The input dimensions include
all the indicated types.

| Fifth excess | Types | Weights | Middle | Product rank | Additional rank |
|---:|---:|---:|---:|---:|---:|
| 6 | 13 | 38 | 240 | 239 | 1 |
| 8 | 1 | 6 | 8 | 8 | 0 |
| 9 | 1 | 6 | 8 | 8 | 0 |
| 10 | 1 | 3 | 3 | 3 | 0 |

The missed column is the first embedding from $(11,-1,-1,-1,-2)$
at $\nu=(11,4,-1,-1,-1)$. The direct six-slot product at
$(11,1,-1,-1,-3)$ raises the boundary rank from three to four.
Its multiplicity in the original quadratic product is one.
The two marked output channels have coefficients $809,897$
modulo $1009$. Either channel detects the column.

It remains to test the quadratic rows of the unmarked groups.
The [marked differential](../spin-ten/upper/#marking-a-vector)
uses one argument of order $m$, with the incoming and outgoing
terms of orders $m+1,m-1$. The two ranks exhaust the middle space
at every weight, and the compositions vanish.

| Vectors | Weights | Incoming | Middle | Outgoing |
|---:|---:|---:|---:|---:|
| 6 | 139 | 1257 | 9262 | 8005 |
| 7 | 54 | 14 | 734 | 720 |

This proves the assertion by the two successive injections.
For the absolute calculation positive linear degrees leave at
most four nonlinear fields. At width ten their
[cohomology](../spin-ten/upper/#marking-a-vector) is confined
to the quadratic row, whose positive size is too small.

~~~sh
python3 -IB seven-three.py --ten | cmp - ten-width.log
~~~
