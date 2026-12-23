# The three-slot cubic residue test

Keep the [regular scalar complex](mixed-regular.md), scaling $5T$ and scalar exterior count two. At excess $4T-4+h$ the following kernels of restriction to the [punctured scalar complex](mixed-tower.md#exterior-degree-one-of-the-ordinary-scalar-complex) vanish.

| $T$ | $h$ |
|---|---|
| $19,21$ | $0,12,16$ |
| $17,19,21$ | $8$ |

The first row exhausts the [three possible frame degrees](mixed-low.md) at scalar count two. The [regular frame inclusion](mixed-gluing.md) therefore removes this component of the absolute obstruction group on the map-rank-four open at orders eleven and twelve. No lower physical choices are required. In the second row $8$ denotes the excess shift of the [lower input to the degree-seven insertion](mixed-seven-input.md). In this row there is no punctured class at all, so $H^2(C;4T+4)=0$.

## Three labelled variations

Use the [cubic residue](mixed-cubic.md) and the [Jacobian coordinates](mixed-jacobian.md). Put
$$
 w=\frac{5(T-1)}2+\frac{5h}4,\qquad d_0=\frac w5-1+\frac h2 .
$$
At $a=h_{0,3}=1$, $\beta=u_{0,1}=-24/5$, use positive jets $u_{j,k}$ of weight $3j+k-1$. The smallest $k$ is $k_0=2$ at $j=0$ and $k_j=0$ for $j>0$. At the pure cubic take labelled derivatives of the invariant
$$
          G=a^{-d_0}F\big((a^{i+l}J_{i,l})_{i+l>0}\big)
$$
in these jets. In a slot of first index $j$ evaluate a derivative in $u_{j,k}$ against the frequency monomial $\xi^{k-k_j}$. Use a separate frequency for each slot. The polynomial $F$ has weight $w$ with $J_{i,l}$ of weight $2i+3l$.

Let $G_r$ denote the resulting polynomial in $r$ frequencies at fixed first indices. Write $H_1=G_1$ and use the [corrected pair](mixed-symbol.md#linear-and-quadratic-terms-together) for $H_2$. Here are the corrections for $H_3$, starting from $G_3$. In each line select the specified labelled slots and leave all others free. Write $\lambda$ for the sum of the remaining frequencies and let $p=d_0+r-\sum j$ using only the $r$ remaining slots.

* For each slot $(0,k)$ with $k\le p$, add to the coefficient of that slot
$$
                  \frac{\binom p k}{\beta}\frac{H_2}{\lambda^{k-1}}.
$$
* For each unordered pair of slots $(0,k),(0,l)$ with $k+l\le p+1$, subtract from the coefficient of those two slots
$$
            \frac{\binom{p+1}{k}\binom{p+1-k}{l}}{\beta^2}
                        \frac{H_1}{\lambda^{k+l-2}} .
$$

The divisions are exact given the preceding conditions. The necessary test at first indices $i,j,l$ is
$$
                (\xi_1+\xi_2+\xi_3)^{\max(d_0+2-i-j-l,0)}
                         \quad\text{divides }H_3.                    \tag{1}
$$

Indeed the residue of $xA^{-p}F_p$ is the coefficient of $t^{p-1}$ in
$$
 \left(\beta+\sum_{k\ge2}u_{0,k}\frac{t^{k-1}}{k!}\right)^{-p}
    F_p\big((u_{j,r}(t))\big),\qquad
           u_{j,r}(t)=\sum_{l\ge0}u_{j,r+l}\frac{t^l}{l!}.
$$
Use the [normalized numerator](mixed-normal.md), independent of $\beta$ for $p>1$. Differentiation only on the numerator produces $e^{t\lambda}$ after polarization, hence the factor $\lambda^{p-1}/(p-1)!$. Differentiation of the denominator in the selected one or two slots multiplies the resulting polynomial respectively by
$$
 -\frac{p(p-1)!}{\beta\,k!(p-k)!\lambda^{k-1}},
 \qquad
 \frac{p(p+1)(p-1)!}
      {\beta^2 k!l!(p+1-k-l)!\lambda^{k+l-2}} .
$$
These are exactly the removed terms. A constant numerator at $p>1$ is excluded by the positive required $W$ weight, since $W(x)=-2$, $W(A)=0$. At $p=1$ there is no differentiated denominator contribution. The remaining numerator terms satisfy (1) by the [slot grading](mixed-symbol.md#the-lowest-polynomial-degree), including the case of zero divisor exponent.

## Finite coefficient rows

For a nonnegative cutoff $m$ take the coefficient of $X^{m+1-3i-k_i} Z^b$ in $H_3(X,1,-1-X+Z)$ for
$$
                   0\le b< d_0+2-i-j-l.
$$
Use all smaller positive cutoffs too and omit negative exponents. A source of weight $a$ in the first slot and frequency exponent $v$ in the third contributes the factor
$$
                    (-1)^{v-b}\binom vb\binom{v-b}{m-a}.
$$
Thus only first-slot weights $a\le m$ enter. At $m=1$ there is just the slot $u_{0,2}$. Unlike a test with two positive first indices this retains the single and double denominator derivatives in all positions. In the cubic monomials of $F$, each of the three factors is differentiated once since every positive-weight Jacobian coefficient vanishes at the pure cubic. In the test through $m$, no cubic column with least factor weight above $m$ occurs. Linear and quadratic columns use the actual second and third Jacobian derivatives throughout.

The following ranks combine the corrected pair equations and the new coefficient rows. The column count includes all linear and quadratic monomials and precisely the indicated cubic columns. The first two tests include every cubic column, since $m=\lfloor w/3\rfloor$. A zero cutoff uses pairs alone.

| $T$ | $h$ | $w$ | $d_0$ | $m$ | Pair rank | Columns | Combined rank |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 19 | 0 | 45 | 8 | 15 | 80 | 2609 | 2608 |
| 21 | 0 | 50 | 9 | 16 | 110 | 4127 | 4126 |
| 17 | 8 | 50 | 13 | 1 | 280 | 389 | 389 |
| 19 | 8 | 55 | 14 | 4 | 336 | 1727 | 1727 |
| 21 | 8 | 60 | 15 | 5 | 408 | 2702 | 2702 |
| 19 | 12 | 60 | 17 | 1 | 570 | 641 | 641 |
| 19 | 16 | 65 | 20 | 0 | 792 | 792 | 792 |
| 21 | 12 | 65 | 18 | 1 | 660 | 792 | 792 |
| 21 | 16 | 70 | 21 | 0 | 978 | 978 | 978 |

## Higher polynomial degrees

Suppose the least nonzero polynomial degree is $L$. The [minor and minimal-weight extraction](mixed-symbol.md#a-minor-at-every-cubic-weight) reduce to $r$ slots for $r=2,3$ with $r\le L$. Indeed freeze one least-weight slot at a time using a nonzero derivative chosen with first index at most one sixth of its weight. Every lower frequency power in this slot is zero. The divisor of the remaining slots has the same exponent upon extraction, by taking the first nonzero power in the frozen frequency. At remaining weight $v$ the divisor exponent is at least $\max(D-\sum j,0)$ for
$$
              D=\left\lceil d_0+L-1-\frac{w-v}{6}\right\rceil ,
              \qquad 2r\le v\le w-2(L-r).
$$
At this leading degree there are no denominator corrections and one uses only the linear Jacobian derivatives.

For $h=0$ and $L\ge4$ take $r=3$. The pure three-slot tests at all $6\le v\le48$ with $D=\lceil(21+v)/6\rceil$ are injective. For example the largest matrix has rank $3114$ on $3114$ columns. It follows that projection of the allowed invariant onto polynomial degrees through three is injective. The first two rows of the table bound the quotient dimensions by one. In each case the [period](mixed-period.md) gives a nonzero element of the quotient, as its punctured one-exterior class does not extend regularly. The entire quotient is therefore the punctured connecting image. The regular kernel is zero by the support exact sequence.

For $h=8$ at $w=55,60$ the pure three-slot tests at $D=d_0+2$ are injective on columns with least weight at most $6,11$ respectively, with ranks $2220,5758$. Thus if $L=3$ remains, freezing one slot leaves $v\le48$. The same bound holds automatically at $w=50$. This time take $r=2$, also for $L\ge4$. For $h=12,16$ use $r=2$ directly at $L\ge3$. The following pair tests are injective throughout and their $D$ values are no larger than the required ones.

| $v$ | $D$ |
|---|---|
| $4$ through $48$ | $\lceil(40+v)/6\rceil$ |
| $49$ through $51$ | $\lceil(47+v)/6\rceil$ |
| $52$ through $56$ | $\lceil(48+v)/6\rceil$ |
| $57$ through $58$ | $\lceil(54+v)/6\rceil$ |
| $59$ through $63$ | $\lceil(55+v)/6\rceil$ |
| $64$ through $68$ | $\lceil(68+v)/6\rceil$ |

Indeed for $h=8$ only $L\ge4$ and $w\ge55$ can require $v>48$, and $v>51$ requires $w=60$. For $h=12,16$ the four respective bounds on $6D-v$ are $54,67,55,68$, with maximum $v$ respectively $58,63,63,68$. This excludes every higher leading degree for all positive shifts.

## Replay

The [coefficient generator](mixed-cubic-slots.py) uses the [same Jacobian recursions](mixed-symbol-jets.md), implemented with labelled subsets in [C++](mixed-cubic-slots.cpp). It compares 54 jet evaluations against the original implementation. Each multiplication and division in a coefficient is taken modulo $1009$, with nonzero denominators. For the divisions by the two-frequency sum the code expands its inverse power at the second frequency zero and keeps exactly the requested coefficient. This is a linear row operation valid on the kernel of the pair equations. The cubic columns are divided by the factorials of multiplicities of identical factors. Those factors are units. All ranks give lower bounds in characteristic zero by nonzero minors. The comparisons are checks of the generator. The proof uses the full matrices.

Run Python 3.10 or newer with a C++20 compiler. The temporary compiled library and the temporary row files are local to the run.

~~~sh
python3 -IB mixed-cubic-slots.py | cmp - mixed-cubic-slots.log
~~~
