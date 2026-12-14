# Heat rates on mixed cycles

This verifies the [acyclic mixed-cycle prescription](../../explore/twisted-holography-N4/annular-handle/unmarked/mixed-cycle.md) and determines when its ultraviolet answer survives **edge-dependent** normal rates. The extension concerns the prescribed ordered heat traces with positive rates. A single propagator on every edge corresponds to identical rows.

Fix a cycle length $l$, a common normal frame, $N\ge2$, and an $l$ by three matrix of strictly positive rates $d_{ji}$, with $j$ labelling the edge and $i$ the normal coordinate. Let the times be $\epsilon s_j$ with fixed $s_j>0$ and $\epsilon$ decreasing to zero. Use the polynomial tags of the prescription. Compare the limiting connected trace with the fully symmetrized trace of the same length.

* Equality on **cochains** for all tags at any one fixed choice of ratios holds exactly for rank one.
* Equality in **cohomology** for all tags and all choices of ratios holds exactly for rank at most two, both relatively and absolutely.

The proofs use scalar tags only for necessity. A scalar test also embeds in a single diagonal auxiliary entry. These criteria transfer to the formal series by the invertibility of the logarithm at constant term one.

## Checks on the regulated trace

The reverse block has to occur once for every mixed or auxiliary edge. If $M$ mixed and $A$ auxiliary vertices have $t$ tag slots filled and $M_a$ mixed vertices have an auxiliary slot, the residual auxiliary half-edge count is $M_a+3A-t=2(t-M)$. As $t\le M_a+A$ this forces $M=M_a$, and all the mixed auxiliary slots are external. On columns the two graded signs in the contraction after insertion cancel. The surviving plus block is odd in the Berezin variables at even spatial degree, hence the positive log determinant at length one. The tangent top degree is two, preserving this sign. Strictly exterior-lowering terms and strictly tangent-degree-raising terms have zero closed trace, independently of the time smoothing.

At isotropic rates the single-edge translation gives the affine fixed point in the main calculation. One may check the multiplier in its alternating affine test directly on Taylor modes. For coordinate $i$ with a single lowering and a single tag factor, mark the cyclic arc from the lowering edge to the tag. The extra unit of occupation on this arc contributes the product of the geometric ratios on its interior edges. The remaining occupations give
$$
 (1-Q_i)\sum_{n\ge0}(n+1)Q_i^n=\frac1{1-Q_i},\qquad
 Q_i=\prod_j q_j^{d_{ji}},\qquad q_j=e^{-\epsilon s_j}.
$$
Here $1-Q_i$ comes from the normal exterior trace. For an ordered list of coordinates on an edge with weights $d_1,\ldots,d_m$ in that order, the translation factor after absorbing the tag signs is
$$
 \Big(\prod_{r=1}^m d_r\Big)\sum_{k=0}^m
 \frac{q^{D_k}}{\prod_{h\ne k}(D_h-D_k)},
 \quad D_0=0,\quad D_k=d_1+\cdots+d_k .
$$
Indeed the Euler count steps through these levels above its terminal value in reverse order. Integrating the exponential between successive lowerings is the convolution of exponentials with these rates, giving the displayed partial fractions. The [script](2026-12-13-mixed-cycle.py) sums all assignments to the three gaps, taking $A=E_{12},B=E_{21},C=E_{11}$ on colors. Thus cyclic orders of $ABC$ have trace one and the other orders have trace zero. The alternating test yields $\prod(1-q_j)/(1-\prod q_j)$ at equal rates one. Extracting each Taylor coefficient in the independent $q_j$ indeed sends this to $\sum_n\prod_j(f_j(n)-f_j(n+1))$ under finite Euler cutoffs $f_j$. In particular a common step cutoff retains the entire response.

For unequal rates one must preserve time ordering. On edge $j$ the factors in the ordered simplex after removing the Euler exponential are $-z_j d_{ji}e^{-t z_j d_{ji}}$ with $0<t<1$, $z_j=\epsilon s_j$ for real heat times. Dropping the exponentials gives the ordinary exponential coefficients up to one extra order in $\epsilon$. The same bound for the error holds if one instead uses the integrated factors $-(1-e^{-z_j d_{ji}})$. In a closed trace of total normal degree $D$ there are exactly $D$ lowerings. The ordinary mode sums give pole order at most $D+3$ at zero time, and the three exterior factors remove three orders. Thus the replacement is valid in the limit. This also checks the smooth profiles of the main calculation with **edge-independent** rates. For $z_j=u_j(1-\mathrm i v_j)$ the word integrals have absolute bounds $\prod|z_j d_{ji}|/m!$ and $|1-Q_i|\ge1-\exp(-\sum_j d_{ji}u_j)$. After collecting the exterior factors, the resulting polynomial majorant in the frequencies is integrable against the rapidly decreasing Fourier kernels.

## The limiting trace at arbitrary rates

The same affine composition in each coordinate gives a common scalar argument $b$ at every tag in the limit. For auxiliary commuting triples $a_j$ it is
$$
 b^i=\sum_j p_{ji}a_j^i,\qquad p_{ji}=\frac{s_jd_{ji}}{\sum_h s_hd_{hi}} .
$$
Indeed the products of intermediate heat ratios tend to one, and the quotient of a single decrement and the total decrement has the indicated limit. Restore color matrices in gap order, symmetrizing inside each gap. For the scalar polynomial $\operatorname{Tr}_k(P(b)^l)$ it suffices by polarization to evaluate the powers of a linear form with coefficients $v_i$. For power $m$ the restored value is
$$
 m![z^m]\operatorname{Tr}_N\prod_{j=1}^l\exp(z H_j),
 \qquad H_j=\sum_{i=1}^3p_{ji}v_i\gamma^i,\qquad
 (\gamma^1,\gamma^2,\gamma^3)=(A,B,C).
$$
This follows by the multinomial expansion. The desired fully symmetrized value is $\operatorname{Tr}_N(\sum_j H_j)^m$. At rank one every column of $p$ is the same probability vector, so the two expressions agree. At rank at most two the matrices $H_j$ all lie in a common plane of linear forms. Choose a volume-preserving scalar basis placing the plane on the first two axes. In the [minimum-row Wick rule](../../explore/twisted-holography-N4/annular-handle/perpendicular/ghost_period.md) diagonalize the first axis. Every contraction needs the second **and** third axes. All these words therefore give the ordinary diagonal evaluation in cohomology. Basis change is legitimate by complexified normal covariance. This proves both sufficiency statements.

## A quartic test at every fixed ratio

For two distinct probability columns $x,y$ of $p$, restore the fourth power of the sum of the corresponding coordinates, using matrices $E_{12},E_{21}$. Equivalently use the scalar tag one plus an indeterminate times this fourth power and extract its linear term, dividing by $l$. Only alternating words have nonzero trace, each one. Select two independent points distributed with masses $x_j$ uniformly on the consecutive unit intervals, and two more with masses $y_j$ in the same way. Ordering points implements the gap order and uniform permutations within a gap. Thus the answer is six times the probability of alternation.

Transform the interval by the cumulative distribution of the first kind of point. Points of the first kind now have the uniform law on $[0,1]$. Denote the independent transformed points of the second kind by $U,V$ and their distribution function by $F$. Alternation requires exactly one uniform point between them. Its probability is
$$
 2\mathbb E[|U-V|-(U-V)^2]=\frac13-4\operatorname{Var}_{t\in[0,1]}(F(t)-t).
$$
Indeed $\mathbb E|U-V|=2\int F(1-F)$ and $\mathbb E(U-V)^2=2(1-2\int tF-(1-\int F)^2)$. The variance uses uniform measure. It vanishes only for identical columns since $F$ is continuous with fixed endpoints. The fully symmetrized value is two. Consequently equality for every tag at this ratio forces all columns identical, equivalently rank one.

## A cubic test in the absolute complex

Restoring $b^1 b^2 b^3$ gives the fully symmetrized trace plus
$$
 \frac12\left(\sum_{j<h<r}\det p_{\{j,h,r\}}\right)\operatorname{Tr}_N(C[A,B]).
$$
Here the three rows in each minor are in increasing order. Assign the three different letters to gaps independently using their respective columns. Equal gaps cancel out of the parity difference because of the internal symmetrization. On three distinct gaps the even minus odd probability is the indicated minor. There are only two cyclic traces. For the scalar tag $1+v(z_1+z_2+z_3)$ the cubic discrepancy of the connected trace is therefore $3\binom l3$ times the minor sum times the commutator trace, as repeated letters have equal cyclic traces. If the rate matrix has rank three, choose a nonsingular triple of rows and take all other time ratios sufficiently small. The sum has a nonzero limit and hence is nonzero at strictly positive ratios. The [absolute calculation](../../explore/twisted-holography-N4/annular-handle/unmarked/auxiliary-frame.md) evaluates this trace as $4\hbar(N\operatorname{Tr}XY-\operatorname{Tr}X\operatorname{Tr}Y)$, nonzero for $N\ge2$.

For example take length three, equal times and $d_{ji}=1+\delta_{ji}$. Then $\det p=1/16$. With $k=1$ and tag $z_1+z_2+z_3$, the logarithm and the generating series both differ from their calibrated values at order $t^3$ by
$$
 \frac{\hbar}4\big(N\operatorname{Tr}XY-\operatorname{Tr}X\operatorname{Tr}Y\big).
$$
The lower traces agree for arbitrary rates by cyclicity. This violates polynomial truncation at $N=2$ and changes the top coefficient at $N=3$. The [receipt](2026-12-13-mixed-cycle.json) checks ten cubic limits by exact polynomial interpolation of the divided differences above. It also exhausts 336 pairs of normalized columns from entries one and two at lengths two through four, independently comparing the ordered exponential coefficients with the variance formula.

~~~sh
python3 -B 2026-12-13-mixed-cycle.py | cmp - 2026-12-13-mixed-cycle.json
~~~
