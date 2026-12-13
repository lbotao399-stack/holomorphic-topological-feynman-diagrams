# Independent check of the nine two-arm series

The [replay](2026-12-13-two-series.py) takes the edge lists and doubled powers from [two.json](../../explore/five-d-cs-costello/order-six/six-core/two.json). It recomputes all 1,478 pairs of moments $H,H_1$ and the first $H_2$ in each family by integrating maxima on cubes. The sums use no automorphism reduction. All three ordered digests agree with [two_series.json](../../explore/five-d-cs-costello/order-six/six-core/two_series.json). The higher sample moment is compared with [two_series.py](../../explore/five-d-cs-costello/order-six/six-core/two_series.py) directly. This checks the scalar series given the input powers. It does not test the reduction from the original nineteen lengths, the gauge tensors, or signs of sums of distinct scalar periods.

| Base | Powers | Tree complements | Nonempty cyclic subsets | Least proper face margin |
|---:|---:|---:|---:|---:|
| 59 | 433 | 81 | 49 | $1/2$ |
| 286 | 640 | 75 | 46 | $1/2$ |
| 383 | 405 | 75 | 46 | $1/2$ |

## Exact scalar moments

Write $M$ for the largest tree-complement monomial and $P=U/M$. The moment of degree $n$ uses the projective integrand
$$
  \prod_e t_e^{\alpha_e}\,\frac{P^n}{M^{13/2}}
   = \prod_e t_e^{\alpha_e}\,\frac{U^n}{M^{13/2+n}}
$$
in logarithmic measure, with the largest of the nine lengths fixed at one. The degree is zero since $\sum_e\alpha_e=26$ and $U,M$ both have degree four. For $n=0,1,2$ expand $U^n$ by ordered tuples of tree complements. Exact nonzero grounded five-column incidence determinants select the trees. For each tuple, add the edge multiplicities to the corresponding $\alpha_e$ and take $q=13/2+n$. Each tree complement contains at least the cycle rank of any edge subset within that subset, since the remaining tree edges there are independent. Thus the new face margins are no smaller than the original ones. The replay obtains the ranks directly by integer matrices and checks every proper nonempty subset for every original power vector.

Here is the cube computation for these shifted $\alpha,q$. On an edge subset $S$ use the maximum monomial $M_S$ over complements of maximal spanning forests in $S$, and denote the cycle rank by $\ell(S)$. On proper subsets integrate
$$
 \left(\prod_{i\in S}\alpha_i\right)
 \int_{[0,1]^S} M_S^{-q}
       \prod_{i\in S} t_i^{\alpha_i}\frac{dt_i}{t_i}.
$$
The prefactor normalizes independent length densities. All bridges drop out with factor one, since they belong to every maximal forest. This leaves just the union of edges in cycles, called a cyclic subset in the table. The empty integral equals one.

For a cyclic subset partition by the edge $e$ with largest length. A maximizing complement can be chosen to contain $e$. Indeed, if the corresponding forest uses $e$, removing it splits its component into two pieces that another edge can reconnect because $e$ is not a bridge. Swapping these edges cannot decrease the complementary product. Consequently on this region
$$
 M_S=t_e M_{S\setminus\{e\}} .
$$
Divide the other lengths by $t_e$. The radial integral is
$$
 \int_0^1 t_e^{\sum_{i\in S}\alpha_i-q\ell(S)}
      \frac{dt_e}{t_e}
 =\frac{1}{\sum_{i\in S}\alpha_i-q\ell(S)} .
$$
For the normalized cube integral, sum the normalized child integrals with weights $\alpha_e$ and multiply by this radial factor. Edges with the same cyclic remainder can be grouped by adding their weights. This integrates every series path at once. On the full nine-edge set omit the radial integration by the projective convention, then divide by $\prod_e\alpha_e$ to remove normalization. With doubled input powers and doubled $q$ this final operation contributes $2^8$ times the weighted sum divided by the product of doubled powers. Every proper radial margin is positive, so the integral defining $H$ is finite. These recursions also prove the prefix factors of the ascending sector formula by iterating single largest-edge removals.

## Convergence and error

Every tree term is positive and at most $M$, giving $1\le P\le81$. For $\cos\theta=(41-P)/40$, the binomial series of
$$
  (1-t e^{i\theta})^{-13/2}(1-t e^{-i\theta})^{-13/2}
$$
has coefficient of degree $n$ bounded in absolute value by $\binom{n+12}{12}$, by taking absolute values in the convolution. At $t=4/5$ the quadratic denominator is $P/25$, so the normalized series has prefactor $5^{-13}$. Absolute domination by the integrable measure for $H$ justifies integration term by term. The replay checks all 861 polynomial coefficients through order 40 by expanding
$$
 \left(1-\frac{41-P}{25}t+\frac{16}{25}t^2\right)^{-13/2}
$$
directly. For the first omitted index $N$ it checks the normalized tail by rational subtraction for every $0\le N\le512$. In particular
$$
 2^{-114} \le
 1 - \sum_{n=0}^{511} \binom{n+12}{12}\frac{4^n}{5^{n+13}}
 < 2^{-113}.
$$
The absolute scalar error is bounded by $H$ times the middle expression. For a signed linear combination each $H$ must be multiplied by the absolute value of its coefficient and these bounds added. This is an a priori truncation estimate. The replay only evaluates the low-order moments listed in the [receipt](2026-12-13-two-series.json).

From the repository root, with the dependencies of the six-core code installed, run

~~~sh
python -B notes/reviews/2026-12-13-two-series.py | diff -u notes/reviews/2026-12-13-two-series.json -
~~~
