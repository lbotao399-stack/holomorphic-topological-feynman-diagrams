# Three vectors in sheaf degree one

At determinant nine put $M=H^1(\mathcal H^{15})$, where $\mathcal H^{15}$ is the gauge cohomology sheaf with its canonical twist. In the physical permutation sign the point transport cohomology in degree three vanishes. The argument includes every Taylor order of both currents.

## The second rotation

Use the [first-jet surjection](lattice.md#from-the-open-calculation-to-principal-parts)
$$
              H^1(\mathcal N)\longrightarrow M .
$$
Its proof at raw count fifteen is unchanged. Representatives in $\mathcal N$ have no spinor momentum, so the [signed permutations](descent.md#lifting-the-transport-equation-on-the-gauge-page) require no momentum replacement on those representatives. Filter by the number $p$ of open paths. The lowering joins two paths or closes one. Each layer is a sum of $\mathcal O(2p-18)$ times products of exterior words of lengths two through five and arbitrary jets of the two-form $D$ and four-form $C_4$. Thus the linear spatial and finite rotation types on $M$ are subquotients of those on first cohomology of the layers.

Identify the four axes with $1,\mathrm i,\mathrm j,\mathrm k$ as in the [three-direction calculation](tail.md#three-independent-momentum-directions). Multiplication by each of the three quaternionic units on the side acting only on the second rotation is a signed double transposition. Its required sign is positive by the [exchange rule](saturation.md#alternation). It fixes the frame, the line cohomology and all current labels. On the [species matrices](lattice.md#colour-coefficients) the even word carries the invariant alternating form $J$. The odd word carries the symmetric square of the second plane. On this three-space the three multiplications act by rotations by $\pi$ about mutually perpendicular axes. Their common fixed space is zero. Consequently a product with a single odd word has no physical component. The parity of fifteen forces at least **three** odd words.

## The quadratic restriction

Let $s,r$ count all currents $D,C_4$, including constant ones, and $n=s+r$. The three odd words use at least nine letters, so
$$
              2s+4r\le6,\qquad n\le3 .
$$
Consider a linear-equivariant restriction on three divergence-free quadratics, including any restriction to the [bracket kernel](third-bracket.md) $K_3$. Transfer the three vector outputs to the target, which therefore contains the rectangle $(9^5)$. Remove the $n$ horizontal momentum strips of the currents, leaving potential columns of heights one and three respectively. By interlacing the first $5-n$ rows must still reach nine each. The number of boxes left, including the six lower quadratic labels, gives
$$
         9(5-n)\le 15-2s-4r+s+3r+6=21-n.
$$
Thus $n=3$, all currents are two-forms and the open factors are precisely three triples. Each exterior triple contributes at most two boxes in the first two rows. These rows contain at most
$$
                    3\cdot2+3+6=15<18 .
$$
This excludes even the unrestricted triple of quadratics. For a scalar restriction the same first inequality with $15-n$ in place of $21-n$ would require $n\ge4$. Thus the scalar term also vanishes.

## Higher Taylor orders

Take a relative cocycle and use the [Lie-weight filtration](third-bracket.md#extension-and-detection), counting a vector of Taylor order $m$ with weight $m-1$. The weight-three restriction is zero by the preceding argument. At the least remaining weight $k>3$ the bracket differential alone gives the cocycle equation. For a passive polynomial spatial type $\mu$ the complementary highest weight is $(9-\mu_5,\ldots,9-\mu_1)$, with first entry at most nine. The [trivial-coefficient third cohomology](third-bracket.md#the-required-third-cohomology) therefore gives an equivariant two-cochain removing that weight. This terminates since the passive degree is $45-k\ge0$. The linear divergence-free algebra contributes nothing in degrees one and two, and in degree three it could only multiply a scalar invariant, already excluded. This proves the assertion.
