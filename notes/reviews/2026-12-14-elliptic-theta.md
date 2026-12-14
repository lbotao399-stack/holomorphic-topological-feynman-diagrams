
## Why only grid lines contribute residues

I also checked [the displaced calculation](../../explore/circuit-general/rational-pole-closure/elliptic_theta.md).
Here is a separate argument by shuffling, with the notation of that note.
Write $Z_P=\sum_i Z_{Pi}$ for a full path displacement. At a grid
vertex $v$ the displacement form is
$$
 L_v=\sum_{P,i} Z_{Pi}\cdot S_{Pi}
     +\sum_P w_P Z_P\cdot\Lambda
     +\sum_Q\left(\sum_P w_P Z_P-Z_Q\right)\cdot S_{Q,i_Q}.
$$
Thus the functions $\lambda_v=1+sL_v$ are additive in the three
grid indices. The following argument allows a generic perturbation
within this additive family, keeping the constant value one at $s=0$.

Take three lists of increments. For each interleaving preserving
the internal list orders, multiply the reciprocals of its nonempty
partial sums. Summing over interleavings gives the product over
lists of the corresponding single-list expressions. Indeed, group
by the last entry. On removing that entry the induction hypothesis
multiplies the proposed product by the full sum in its list. Their
sum cancels the last denominator. This proves a rational identity,
so no signs or reality restrictions on the increments are needed.

Now fix $v$ and impose $\lambda_v=0$. On paths through $v$, use
the increments of $\lambda$ before $v$ in reverse order and with
reversed sign, and take the forward increments after $v$. Each
list depends only on the corresponding coordinate. For either
part the successive partial sums are precisely the values at
its vertices other than $v$. Applying the identity to both parts
gives
$$
 \left.\sum_{\gamma\ni v}\prod_{u\in\gamma\setminus\{v\}}\lambda_u^{-1}
 \right|_{\lambda_v=0}
 =
 \left.\prod_{u:\,\#\{P:u_P\ne v_P\}=1}\lambda_u^{-1}
 \right|_{\lambda_v=0}.
$$
This is the coefficient of the reciprocal linear factor before
multiplication by the polynomial weight. Thus only pairs on a
single line of the grid are needed. Each vertex has
$\sum_P(n_P-1)=2H$ such neighbours. Counting unordered pairs
on $M=n_A n_B n_C$ vertices leaves $HM$ of them.

For completeness, additive data allow a generic chamber with
simple projected pair intersections. Associate to a vertex the
concatenation of its three coordinate indicator vectors. No three
distinct such vectors are affinely dependent, since a line through
two different binary vectors has no third binary point. Hence
generic additive affine forms on the weight plane have no triple
intersection and no parallel pair. A shear of that plane makes
the first coordinates of all pair intersections distinct. Boundary
and branch coincidences can be avoided by generic translations and
linear changes. In particular on a common intersection neither
horizontal endpoint of the remaining interval is forced. These
are finitely many polynomial nonvanishing conditions and can be
imposed within the real open chamber of the partial fraction
calculation.

For a pair write $r$ for the pole of the reduced integrals and
$F,B$ for the cubic and slope on either side. The two residues
divided by their own slopes are opposite, since the paths containing
both vertices give the same remaining factors at the intersection.
After differentiating, the exact differential of
$-B\dot r\sqrt F/(F(r)(t-r))$ has the required double coefficient
and simple numerator coefficient $B\dot r F'(r)/(2F(r))$.
Subtracting leaves the common multiplier
$-\tfrac12\frac d{ds}\log(F(r)/B^2)$ on both sides. This derivative
is rational. The other pole removals cost only the two cubic
moments per vertex and the endpoint constant. The order bound is
therefore $1+2M+HM$.

Finally the pre-fraction integral is locally analytic jointly in
all vertex data near $s=0$, by boundedness on the four simplices.
A nonzero differential relation of this order can be cleared
of denominators along any generic additive perturbation. Divide
out the lowest perturbation power among its coefficients. Passing
to zero gives a nonzero relation of at most the same order for
the physical germ. This limit is taken on the combined integral.
