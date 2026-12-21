# Collecting the prism and bipartite periods at total powers 62 and 70

Use the [nine-edge scalar](soft_core.md#the-two-rational-coordinates) at pole $q=31/2$ for the ten classical vertices or $q=35/2$ for one cubic marking. In each case the total power is $4q$. The input is a linear combination of convergent monomials. The output is the pair multiplying $\pi^2,\pi^4$, before the graph prefactor.

The [star rows](soft_pairs.md#scalar-integration-and-controls) in the original edge numbering are
$$
 \begin{pmatrix}1&2&5\\4&3&8\\7&6&0\end{pmatrix}
 \quad\text{and}\quad
 \begin{pmatrix}0&3&4\\1&5&7\\2&6&8\end{pmatrix},
$$
respectively. On the prism the last row gives the three direct factors $(\alpha-1)!\,u^{-2\alpha}$ in the corresponding distances. The first two rows may be exchanged. All six column permutations just relabel the terminal triangle. For the bipartite graph any row permutation and a transpose are also allowed. Thus one scalar serves each orbit of the groups of orders $12$ and $72$. Coefficients in a bin are **summed**, even for a smaller orbit.

After the [three-point transform](../../../../circuit-general/three-point-periods/) put the perimeter equal to two. For each star use the shifted exponent $q+1/2-i$ for a distance of power $i$, and clear a common denominator across the requested stars. The direct factors instead use $2\alpha$ and need no denominator. If $A,B,C$ are the three row polynomials and $c_{ABC}$ the accumulated input coefficients, multiply in the order
$$
 \sum_{\substack{A\\\text{first rows}}}A
 \left(\sum_{\substack{B\\\text{second rows}}}B
 \left(\sum_{\substack{C\\\text{last rows}}} c_{ABC} C\right)\right).
$$
The [native accumulator](angular.cpp) uses five bits per input power and six additional bits for each retained row sum. The maximum power is $17$ and three such powers sum to $51$. Three rows therefore fit in $63$ bits. For $r$ stars the Laurent convergence check bounds each shifted product exponent by $(q+1/2)r+2q-1\le88$ before multiplication. All factors have nonnegative stored exponents, so summing the packed seven-bit fields produces no carries. Products and sums of coefficients use GMP integers. The [Python driver](angular.py) restores the denominator to power $r$, sorts the three distance powers, adds batches over the rationals, and applies the [triangle moments](soft_prism.md#a-shifted-three-point-integral) once. In that recurrence the exponent of $(1-u)(1-v)(1-w)$ is $q-3/2$. The exterior factor after removing $\pi^2$ is
$$
 \frac{2^{2q-1}\sqrt{\pi}}{\Gamma(q)\Gamma(q-1/2)} .
$$

## Replay

Use C++20, GMP with its C++ interface, Python with python-flint, SymPy and NetworkX. Run

~~~sh
python3 -IB angular_check.py | cmp - angular_check.log
~~~

The [check](angular_check.py) compares both symmetry orbits with individual scalar integrals at each pole. At $q=35/2$ both [test inputs](angular_check.log) contain a power of $17$. It includes the two signed 128-bit endpoints, a larger integer multiplier, cancellation across batches and invalid inputs. It then regenerates every numerator in classes 29 and 16 of [the double-edge calculation](soft_double.md), checking both coordinates including the graph factors on $3\,751\,603+13\,253\,875$ entries.

For a binary input, each record is one unsigned byte per exponent in `order`, followed by a signed little-endian coefficient of `width` bytes. Add the exponents to the specified offsets. Set the omitted power by the specified total, defaulting to 62. Use `total=70` at the marked pole. The equivalent `add` method reads a FLINT integer polynomial. `integral()` closes the collector. An optional batch limit bounds the number of resident bins up to one block of 65,536 records. The return value of `add_file` is the record count, to be checked against the generating calculation.

~~~python
with Collector(k33, batch_limit=8_000_000) as obj:
    count = obj.add_file(path, order, offset, missing, scale=1, width=16)
    pair = obj.integral()
~~~
