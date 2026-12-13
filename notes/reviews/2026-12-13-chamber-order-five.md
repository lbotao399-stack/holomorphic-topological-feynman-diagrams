# Independent check of the ordered crossing series and the order-five path

[Method and graph](../../explore/line-defects/4d-cs-crossing/chambers/README.md) ·
[Separate computation](2026-12-13-chamber-order-five.py) ·
[Exact checks](2026-12-13-chamber-order-five.json)

I obtain equality of the full rational number in
[path5.json](../../explore/line-defects/4d-cs-crossing/chambers/path5.json)
for all depths zero and all three binomial orders zero. This checks one
term with the factors $(2\pi)^{-9}z^{-5}$ removed. It leaves the full
integral's sign open.

## Convergence check at arbitrary order

I use the notation of sections 1–4 of the method above. Each derivative
supplies one heat parameter and one barred difference. At the shifted
depths the minimum spanning tree and separating forest have equal weight.
Inserting the edge in any separating forest contributing to its barred
difference produces a tree. The combined depth of that parameter and
difference is therefore nonnegative, even when absolute coefficients are
taken first.

Here is a stronger suffix estimate. For any nonempty weak suffix $W$
write $n$ for its number of horizontal numerators. Let $d_x,d_y,d_z$
be the respective rank losses upon deleting $W$ from the three incidence
matrices. In the nonzero wedge the horizontal differential rows used on
each axis already form a basis. Deleting $W$ removes $2|W|-n$ of these
rows in total. Hence
$$
 d_x+d_y\le 2|W|-n .
$$
For the spectral rank, identify both lines with ground. No edge is a
bridge there. A bridge would isolate a component of $w$ trivalent bulk
vertices with exactly one outgoing flag. Its number $k$ of internal
edges would satisfy $2k=3w-1$, violating the exterior test
$2k<3w-3$. Deleting the first edge of $W$ therefore costs no spectral
rank, and $d_z\le |W|-1$. Per unit of positive shifted heat depth the
net coefficient after reserving the gap slack $s$ is at least
$$
 2|W|-n/2-(d_x+d_y)/2-d_z\ \ge\ |W|-d_z\ \ge\ 1 .
$$

In a nonempty strong prefix $P$, write $n$ for the horizontal numerator
count there and $r_x,r_y,r_z$ for the ranks on $P$. Twice the net
coefficient is bounded below by
$$
 (r_z-n)+(r_z+r_x+r_y-2|P|).
$$
The first term is nonnegative because each such numerator uses an
independent barred differential. The second is positive on each
component by the exterior test, since a strong path between lines
would reduce the minimum forest weight upon joining its two components.
The two depth lengths are $\nu$ and $\max_e a_e-\nu$ respectively
for strong prefixes and weak suffixes. This yields the improved bound
$$
 L\ge s+\max_e a_e-\nu/2 .
$$
The gap assignment in the main proof gives
$\max_i b_i\le s+\max_e a_e/2$, sufficient together with this bound
for absolute summation after spectral integration. The two scale
integrals give $\Gamma(E)\Gamma(h+J)/2$. The $h$ barred factors
contribute $2^h$ and all $h+J$ mean denominators cancel against the
power of $U$ from integrating the heat scale. I also checked that the
binomial retained fraction bounds multiply for mixed numerator signs
by applying them separately to its positive and negative monomials.

## Direct path calculation

The check imports neither production script. It reads the target only
after completing the rational integral.

* I form the wedge by exterior multiplication in the 18 Wilson and
  bulk differentials, using a bit for each. Removing pairs of equal
  labels in flag order, including the nine edge and four bulk signs,
  gives overall sign $-1$. There are 44 surviving words, each with
  coefficient of absolute value one after removing $2^5$.
* Pin B and keep A as a fifth variable in the bulk Laplacian. The
  determinant and the minor removing A give $T$ and $U$, respectively.
  Cramer's rule with A set to one gives each voltage multiplied by $U$.
  At the upper corner $U=55$ and $T=75$.
* For each of the 39 distinct barred edge sets I multiply the five
  voltage differences, each with its denominator already removed, and
  all nine heat parameters. I use polynomial antiderivatives on
  $[1/2,1]$. At each step integrate both the ordinary polynomial and the
  polynomial with one previous variable fixed, adding to the latter
  the ordinary polynomial evaluated at the current variable equal to
  one. This sums each fixed heat coordinate exactly once. The receipt
  records every such rational integral by its five edge labels.
* Each axis has seven gaps and exactly two horizontal factors. I
  enumerate all $8!/3!=6720$ coordinate orders per axis and integrate
  every resulting product by eight equally weighted points. For
  $j=0,\ldots,7$, take the free gap $i=1,\ldots,7$ at
  $3/4+(-1)^{\operatorname{popcount}(i\,\&\,j)}/\sqrt{48}$, where the
  exponent counts common set bits of $i,j$. A fixed gap stays at one.
  Orthogonality of the seven nonconstant sign columns gives the exact
  mean $3/4$, variance $1/48$ and zero cross covariances. The sum of
  every linear radical contribution vanishes. This rule is exact on
  all polynomials of total degree at most two, with unused coordinates
  contributing their interval masses.
* The two axes are independent at $\theta=\pi/2$. I sum over the choice
  of axis and gap fixed at one, restore free volume $2^{-13}$ and divide
  by the ninth power of the sum of the two upper-corner energies. The
  183 energy levels cover $6720^2\cdot9\cdot14=5\,689\,958\,400$ charts.
  The final factor is $-2^4\,8!\,4!/(55\cdot75^5)$.

Replay from this directory with Python and python-flint.

~~~sh
python3 -B 2026-12-13-chamber-order-five.py | cmp - 2026-12-13-chamber-order-five.json
~~~
