# The horizontal scalar test

After the [pure-vector change](../connecting.md), take the four-index coefficient $J_i$ and its scalar connecting coefficient $S$. Write $b_h$ for the strict bracket on $h$ vector slots, with the coefficient type specified by its argument. The equations are
$$
       b_8 J_i=\partial_iS,\qquad b_9S=0,\qquad e[S]=0.
$$
Here $\partial_i$ is total differentiation and $e[S]$ is the integrated class. We use the [sector $000$](../bracket/) with all polarizations horizontal. It has $11594$ four-index columns at eight slots and $3223$ scalar columns at nine slots. The separate scalar ranks leave
$$
                         3223-1737-1483=3 .
$$
All three are removed in the joint rank bound below.

## Gradient and integration

At momentum $q$ use the horizontal polarization $(-q_2,q_1,0,0,0)$. For $b_8J_1-\partial_1 S$ retain the four-index probes. If the target excess in slot $i$ is at least two, lower it by one, evaluate $S$ with the sign restoring the ordered profile, and subtract the result multiplied by $(q_i)_1$. Add the contributions of all such slots. This takes the homogeneous part of the total first momentum times $S$.

Write $L$ for the following $576$ scalar evaluations. In the first three slots take momenta $t_iq_i$, $1\le i\le3$. In slots four through eight keep $q_i$ fixed. For the ninth use
$$
            -\sum_{\substack{1\le i\le3\\\text{scaled slots}}} t_iq_i
            -\sum_{\substack{4\le i\le8\\\text{fixed slots}}} q_i .
$$
Extract the coefficient of $t_1^3t_2^3t_3^3$. The strict fields have Taylor order at least two, and the horizontal polarization scales once more. Thus the first three excesses must be one. Use the ninth momentum at $t_1=t_2=t_3=0$ and alternate all assignments to the other six slots. The equal-order permutations are already included in each ordered evaluation.

The equality $e[S]=0$ implies $LS\in\operatorname{im}(L b_8)$ on scalar eight-slot cochains. In fact the coefficient of all five translations in a primitive gives
$$
                       S=b_8 S_0+\partial_i U^i .
$$
The second term comes from its four-translation coefficient and vanishes on balanced momenta. This implication requires no injectivity of the integration map.

## Cost of scalar boundaries

The scalar eight-slot projection has dimension $2629$. The bracket on horizontal waves involves only horizontal waves, since the bracket polarization is their two-dimensional momentum determinant times the horizontal polarization at the summed momentum. Therefore $L b_8$ factors through this projection.

The [calculation](gradient.cpp) gives $2347$ independent divergences there. For a scalar column remove one momentum occurrence from a slot of excess at least two and replace it by the total momentum. The free index left on removing that occurrence gives a strict vector coefficient. On expanding the replacement, discard repeated determinant rows and self-pairings. Restore the determinant row orders and the order of the slots with their signs. These are actual divergences before restriction. Their brackets are divergences as well. Indeed apply the square of the relative differential to $T_iU^i$, with $T_i$ the four-translation product of the [translation lift](../connecting.md#the-translation-lift). Its top coefficient is $b(\partial_iU^i)-\partial_i(bU^i)=0$ up to an overall sign.

Adding strict seven-slot boundaries gives $2398$ independent columns killed by $L b_8$. The [rank transcript](gradient.log) is over the field of seventeen elements. These columns have integral lifts, hence over the rationals
$$
                       \operatorname{rank}(L b_8)\le2629-2398=231 .
$$

## Joint rank

Use the strict equations and the balanced evaluations on the same columns. The [replay](replay.py) gives the following consecutive rank increments modulo seventeen.
$$
\begin{array}{c|r|r}
 \text{test}&\text{rows}&\text{increment}\\\hline
 b_9 S&2064&1483\\
 b_8 J_1-\partial_1S&9515&8182\\
 LS&576&232
\end{array}
$$
In the middle test the four-index columns alone have rank $8180$. Quotienting the balanced rows by $\operatorname{im}(L b_8)$ costs at most $231$ over the rationals. The resulting lower bound is
$$
 \begin{aligned}
   1483+8182+232-231&=8180+1486,\\
   3223-1737-1486&=0 .
 \end{aligned}
$$
The gradient supplies two additional ranks and integration supplies the third.

For combination with later sectors, first add the ranks modulo seventeen and deduct the boundary cost only once over the rationals. Every retained four-index combination annihilating the $9515$ probes still vanishes on this entire test, taking $S=0$. All higher-sector columns vanish here as well, also after fusion and multiplication by total momentum. Thus the later scalar tests can start with no $000$ scalar columns. Their pivots add independently of the retained four-index calculation because $b_9 S$ does not involve $J$. The scalar incoming rank is subtracted separately. Indeed changing the lift by $(\partial_i S_0,b_8 S_0)$ projects to all scalar boundaries, independently of changes $(b_7 J'_i,0)$. This rank calculation leaves the four-index and higher-sector tests in force.

Run `python3 -IB replay.py` with a C++20 compiler and BLAS.
