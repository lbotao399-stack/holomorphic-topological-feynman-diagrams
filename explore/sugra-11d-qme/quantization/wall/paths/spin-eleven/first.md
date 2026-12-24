# The first family and the free grades at determinant eleven

Fix $h$ positive vector arguments, gauge degree $25-h$ after the two spinors and spatial weight $55+h$. Use the [generator filtration](../spin-ten/comparison.md#the-generator-filtration) at $m-l\le5$ odd, with $2m$ the Clifford degree and $l$ relative momentum order. This calculation concerns the first family and the free grades $m>8$. It includes the equations on the two auxiliary edges of the first family.

Use strict vector fields of orders at least two and take invariants of the linear traceless algebra. The strict excess is the sum of the orders minus the number of strict slots. Two bounds will be used.

1. In the relative quotient through strict excess four the total degree-twenty-seven cohomology on these terms is zero.
2. At strict excess greater than four, the gauge support has no overlap with the strict vector cohomology at $h\le7$, even allowing a factor of linear cohomology from among those $h$ slots. The same exclusion holds before the excess cutoff for $4\le h\le7$. In fact at $h\le3$ the only passive possibilities are on the quadratic row with no linear factor.

## Spatial bounds

Use [the reflected order and the seven-dimensional skew matrix](../spin-ten/first.md#the-seven-dimensional-skew-matrix). The insertion and cap comparisons are unchanged. Write $f=m-l$, use $s,R$ closed two- and four-forms, and set $q_c=2s+4R$. At the new degree the unmarked budget and the omission count before subtracting marked costs are
$$
 e_0=8+f-h-q_c-j+p,\qquad
 e_0+f-j-7=1+2f-h-q_c-2j+p .
$$
Here $j$ counts cochains of the last odd replacement, and $p=0,1$ is the even lowering chain degree. The [enumeration](first.py) uses the previous marked lengths, endpoint counts, two-column weight interval and ordinary lowering sign. The budget is at most twelve, so it suffices to use $f=-1,1,3,5$, $j\le6$, $s\le6$, $R\le3$. Ten omissions would require $f=5$ and at most two marks. The last column weight $5-f-p-|W|+i_1$ for $|W|$ marks and $i_1$ first endpoints would then be at most two. It must be at least five if both initial rows are omitted. Thus the first pair is represented among the selected positions and the bound $11+h$ on its length suffices.

For [the artificial negative grades](../spin-ten/first.md#the-end-tests) use chain degree $i=0,1$ at one higher gauge degree. The excess over one letter per path, plus $q_c$, is $9+m-h+i$. Retain the condition $2m+1+t\le0$ in degree one with $t$ the length of the diagram tail. Use the relative momentum strip with $l\ge0$ and $m-l$ odd. On the odd chain edge put $m'=f+i$ as in the [odd comparison](../spin-ten/first.md#replacing-the-last-odd-chain). Here
$$
 t=15-2m',\qquad 8+m'-h\ge7+t,
$$
so $m'=5,6,7$. The chain degree zero is included. On the cochain edge $t=17-2f+2j$ and even $7+f-j$ is less than $7+t$. In the free grades, if $x,b,c$ count singleton, triple and quintuple paths then
$$
 25-h=x+3b+5c+q_c,\qquad x\le5,\qquad
 3m-10+2c\le25 .
$$
Consequently $9\le m\le11$, $c\le4$.

On all three ranges first impose the horizontal strip and column conditions of the earlier calculation. Then use the [passive vector tests](../twelve/transport.md) at complementary weight $(11-w_5,\ldots,11-w_1)$ for the entire coefficient of type $w$. Before attaching the currents one may instead remove their horizontal strips and potential columns from the required coefficient types. Include lower strict degrees from the linear exterior generators in degrees three, five and seven.

One further marked rank is needed. In degree seven the uncovered weights are
$$
                  (10,10,4,4,z),\qquad -7\le z\le2 .
$$
Mark once by the [Euler insertion](../spin-ten/upper/#marking-a-vector). The degree-six type $v$ has $10\le v_1\le11$, $v_2,v_3\ge4$. If $v_2\ge5$ the previous six-vector result applies since the positive entries sum to at least nineteen. Otherwise $v_2=v_3=4$. This excludes excess six by the bound of twelve positive boxes and excludes all higher unmarked degree-five types by their second row. The marked calculation on the degree-five quadratic row gives
$$
     58\text{ weights},\qquad
     10+590=600
$$
for the incoming and outgoing ranks in the middle multiplicity space. This finishes the high-vector exclusion.

## The remaining currents

Filter by the cycle count before taking the gauge and transport differentials in the relative quotient. At fixed count the cyclic cohomology gives the natural closed-form current representations. The open coefficient is tensored with them before taking vector cohomology. Filter that gauge cohomology by the derivative degree of the open coefficient only. On the associated terms just the linear fields act on this coefficient, while the currents retain their full Lie derivatives. This use of the cycle filtration is confined to the relative quotient. Above four it is only used for bounds on linear representations.

The [record](first.log) gives the following upper bounds on types of the open coefficient. All survivors have $R=0$. In the first family away from its edges they all have $f=5$. The columns headed by ranks test one labelled current at a time on a necessary superset of intermediate weights. In particular their dimensions need not equal the number of final coefficient types.

| $h$ | $s$ | Types | Incoming | Middle | Outgoing |
|---:|---:|---:|---:|---:|---:|
| 0 | 2, 3, 4, 5 | 48, 81, 102, 10 | | | |
| 1 | 1 | 6 | 0 | 6 | 6 |
| 1 | 2 | 66 | 0 | 39 | 39 |
| 1 | 3 | 21 | 0 | 51 | 51 |
| 1 | 4, 5 | 29, 3 | | | |
| 2 | 1 | 7 | 0 | 9 | 9 |
| 2 | 2 | 43 | 0 | 49 | 49 |
| 2 | 3 | 52 | 0 | 72 | 72 |
| 2 | 4 | 10 | | | |
| 3 | 2 | 4 | 0 | 9 | 9 |
| 3 | 4 | 3 | 44 | 943 | 899 |

In degree zero constant jets suffice by volume-preserving straightening on the rank-four open, composing with the inverse linear change at the origin. For every listed open type $w$, $55-|w|-2s$ is strictly positive, so these jets give zero. In degrees one and two with $s\ge4$ use the [point contraction](../marked-scaling.md#point-assertion). Each type has fewer than eleven columns, so the base weight $110+10v-10b$ is positive for $v$ vertical ghosts and $b$ vertical indices. This gives vanishing also in the relative complex by the absence of positive linear cohomology below degree three.

To justify the excess cutoff for these arguments, in each fixed open type and current count filter by strict excess. The first page brackets the strict vectors alone. In degrees at most four its support is only the quadratic row, by the [marked-width calculation](../twelve/transport.md#one-further-row-of-the-marked-vector-calculation), since the signed first entry is at most eleven. Thus the filtered differential out of degrees zero through three can have only the first step, which adds one quadratic. No required outgoing step was cut off. The absence of the middle support at four needs no outgoing step.

For the displayed ranks use the [one-label calculation](../../../odd/sextic/#the-quadratic-action) on the quadratic row. After polarization take first the action on one label, filtering by the momentum degrees on all remaining labels. Each later label adds one horizontal strip and one box. Merge the allowed intermediate weights for the same $h,s$ and test each once. The ranks modulo $1009$ exhaust all middle dimensions and therefore suffice over characteristic zero. Polarization is undone by averaging. No later label action is needed.

The [replay](replay.py) regenerates the rational quadratic products and their reductions and reconstructs the entire log. Use Python 3.11 or newer with NumPy and python-flint.

~~~sh
python3 -IB replay.py --check
python3 -IB replay.py
~~~
