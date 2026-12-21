# Testing the eleven-input scalar on thirteen configurations

Apply [(2) and (3)](README.md#scalar-equations-and-the-recovered-third-primitive) with the same displayed scaling. Let $L_{11}$ be the unknown scalar in (2). Its required response is minus the response of (3) for $J,B$ plus half that for $K,K$, modulo common covectors and the individual momentum lines.

Each of the $223$ entries in [eleventh.json](eleventh.json) pairs two lists of four masks. Read the left masks on positions $(0,1,2,3,4,5)$ and the right masks on $(0,1,6,7,8,9,10)$, with the least significant bit selecting the first position. Form four-row momentum determinants in the indicated slot order. Multiply the eight determinants and sum over all $11!$ simultaneous permutations. The two shared positions are ordered. For each such choice split the remaining nine into groups of four and five. Permuting within both groups gives
$$
 11\cdot10\binom94\,4!\,5!=11!
$$
summands with no factorial divisor. Every position occurs at least twice.

The [replay](eleventh.py) applies (2) to these columns at eleven conserving twelve-momentum configurations, with $66$ fusions in each. For each configuration subtract the common covector fixed by the first two momentum lines and wedge each difference with its own momentum. Retain all $12\cdot6=72$ coordinates. Over the rationals the resulting $792$ rows have coefficient rank and augmented rank $223$. Together with the scalar dimension this proves that the columns are a basis. The [coefficient list](eleventh.json) gives the unique possible restricted solution, with least common denominator $3960900780849001414656000000$.

Two further configurations are the [original probes](seven_plane.log). On both, every wedged difference vanishes and the two resulting wave values are
$$
 -\frac{296699052764}{175},\qquad -\frac{1007718111712}{175}.
$$
These tests establish uniqueness conditional on existence. The [separating calculation](separate.md) and the [intersection formula](hodge/) each prove existence on all rank-four scalar inputs. A full five-dimensional primitive remains open.

Run with Python, python-flint, NumPy and Clang.

```sh
python3 -IB eleventh.py | cmp - eleventh.log
```

The [integer evaluator](eleventh.cpp) checks the absolute minor bound $64$. Each two-factor product has absolute value at most $4096$, each of the two partial sums at most $120\cdot64^4=2013265920<2^{31}$, and the final absolute sum is at most $11!\cdot64^8<2^{127}$. Four configurations run in parallel integer lanes.
