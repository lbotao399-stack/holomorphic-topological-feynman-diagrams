# Gaussian check of the regulator in the angular crossing calculation

Consider the [analytic weight](../../explore/line-defects/4d-cs-crossing/fourth/variation/limits.md)
$\prod_{i<j}(r_{ij}/\sqrt{1+r_{ij}^2})^\eta$, including pairs without edges, applied **after** the line derivatives. Here $r_{ij}$ is Euclidean distance in all four real coordinates. I obtain the following comparison by a separate method.

* For each unmarked ordered crossing integral its analytic continuation from large positive $\eta$ along $\Re\eta>0$ tends, as $\eta\downarrow0$, to its value with independent positive heat intervals exhausted.
* The same is true on a unit sphere of relative coordinates for a homogeneous degree-zero collision form with holomorphic polynomial inputs. This includes the one-angle coefficient of a rotating line link.

Here unmarked means that there is no extra logarithmic differential from differentiating the weight. The proof below compares the values on the two sides of the residue argument. It does not impose a value for a collision by differentiating a regularized amplitude at a singular parameter. The [finite replay](2026-12-13-angular-regularization.py) and [incidence data](2026-12-13-angular-regularization.json) independently check the inequalities through crossing order four.

## 1. A Gaussian representation which includes nonedges

Write $x=r_{ij}^2$ and let $Y>0$. For $0<\Re\alpha<1$ one has
$$
 \left(\frac{x}{x+Y}\right)^\alpha
 =
 \int_0^\infty Y e^{-uY}\,du
 \int_0^1
 \big(1-e^{-ux/(1-h)}\big)
 \frac{h^{-\alpha}(1-h)^{\alpha-1}}{\Gamma(1-\alpha)\Gamma(\alpha)}\,dh .
 \tag{1}
$$
Indeed integrating $u$ gives $x/[x+Y(1-h)]$, and substitution $b=h/(1-h)$ in the remaining beta integral proves (1). The density in $h$ has finite total variation locally uniformly on the strip. For real $\alpha\downarrow0$ it is a probability measure concentrating at one, since the mean of $1-h$ is $\alpha$.

For a crossing take $Y=1$. For a collision link use squared relative radius $Y$, so $x/(x+Y)$ restricts to the desired weight at radius one and is invariant under common rescaling. Use $m$ copies of (1) per unordered pair, with $\alpha=\eta/(2m)$. Take $m$ large enough to overlap the regime of absolute coordinate convergence. Expanding the product of differences in (1) gives finitely many ordinary Gaussians with extra nonnegative conductances on arbitrary pairs. The bounds must be uniform in those conductances.

## 2. Crossing graphs

The two lines are transverse and separated by a nonzero spectral difference $z$. Constants can be chosen uniformly on compact subsets of these conditions. Take the full exterior numerator of the [propagator](../../explore/line-defects/4d-cs-crossing/individual-bulk/remaining_topologies.md), including the bulk $dz$ differentials. Its denominator uses
$$
 r^{-4}=\int_0^\infty t e^{-tr^2}\,dt,\qquad \lambda=\sqrt{t}.
$$
A holomorphic endpoint derivative on an edge only multiplies the integrand by a signed power of $t\,\Delta\bar z$. Angles and ordering involve the horizontal coordinates only.

For the spectral variables, integrate the Gaussian first. There are no holomorphic polynomial factors at a crossing, so every product of barred differences evaluates at the harmonic means. This follows by simultaneous phase rotation about the mean. Regard the two line values as the source and sink for a resistor network, with all extra conductances from (1) included. Write $C$ for its effective conductance at unit voltage. Then the spectral exponential after completing squares is $e^{-C|z|^2}$, and
$$
 |\Delta\bar z_e|\le |z|,\qquad
 t_e|\Delta\bar z_e|\le C|z|.
$$
For the second bound use a potential threshold strictly between the two endpoint potentials, missing every vertex value. Currents across this cut are nonnegative in the descending direction and sum to $C$. Equal endpoint potentials give zero current. These bounds allow every derivative multiplier to be absorbed by half the exponential. Moreover a barred numerator on a strong edge $\lambda_e\ge1$ contributes $\lambda_e^{-2}$ after the same absorption. A horizontal numerator on any edge contributes $\lambda_e^{-1}$ by absorbing half the horizontal Gaussian. The ordered domain is bounded by the entire horizontal space after taking absolute values at this step. Positive additional conductances can only decrease the resulting Gaussian volumes.

### Simultaneous scale bounds

Order the original $\lambda_e$ decreasingly, inserting the number one in the order. For an edge subset $S$ let $R(S)$ be the rank of its difference constraints on all real integration variables. Write $v$ for the number of bulk vertices and $l$ for the number of line slots of a connected component of $S$. The ranks per component are
$$
\begin{array}{c|cc}
 & R & \text{rank of barred spectral differences}\\ \hline
 \text{bulk alone}&4v-4&v-1\\
 \text{one line}&4v+l-1&v\\
 \text{both lines}&4v+l&v .
\end{array}
$$
Indeed choose oblique horizontal axes along the lines. The component can move by a common horizontal translation along every line to which it is attached. The homogeneous spectral constraints fix the bulk spectral variables as soon as there is a line slot. The horizontal norm is uniformly equivalent to the norm in these axes. Select independent rows of the constraints greedily in decreasing scale order. Keeping just those squares in the Gaussian bounds the volume by a constant times the product of inverse row scales. On every prefix $S$ the number selected is $R(S)$.

Let $h$ count the edges of a component and $b$ those with barred rather than horizontal numerator. The $h-b$ other numerators each use a barred differential. Hence $b$ is at least $h$ minus the spectral rank in the table. In ordinary logarithmic scale measure an edge contributes $\lambda^4$ before numerator and volume factors. A strong prefix therefore has excess $R(S)-3|S|+b(S)$ over its positive growth powers. Here $b(S)$ is the sum over its components. For a component touching both lines, a path of edges of scale at least $\lambda_{\min}(S)$ gives $C\ge\lambda_{\min}(S)^2/|S|$ by restricting to that path. The reserved exponential controls every ratio with such a prefix.

For the other nontrivial components the excess is at least
$$
 3v-3-2h\quad\text{for bulk alone},\qquad
 3v+l-1-2h\quad\text{on one line}.
$$
Both bounds are strictly positive for a nonzero exterior product. In the relative partial coordinates the respective dimensions are $3v-3$ and $3v+l-1$, after subtracting the common translations. Each edge form contracts to zero with the simultaneous dilation assigning weights $1,1,2$ to the horizontal and barred coordinates and weight one to line parameters. Therefore the full relative degree cannot be attained. A component with line points alone has either no edge or a vanishing same-line pullback. These arguments apply before dropping any ghost terms.

For a nonempty weak suffix $W$ let $S$ be its complement among all edges and put $R_{\rm all}=R(S\cup W)$. It suffices to check
$$
 3|W|>R_{\rm all}-R(S).
$$
Include isolated vertices as components of $S$. Every full component of a nonzero graph touches both lines by the same degree bounds. A bulk-only component of $S$ costs four lost ranks and has at least three free flags by trivalence and the internal form bound. A one-line component costs one and has at least one free flag. Every weak edge supplies two flags, counting both even when they lie in one component. Multiplication by $3/2$ gives a strict bound whenever any rank is lost. If none is lost, the suffix is nonempty. This also proves the weak-scale estimate for the scalar majorant $\prod_e(1+r_e^2)^{-3/2}$, using the gamma integral with edge weight $t^{1/2}e^{-t}\,dt$ and all large scales exponentially damped.

These strict inequalities are simultaneous. In logarithmic variables take the successive gaps in the decreasing order split at one. A positive gap above one grows exactly its prefix, and a gap below one shrinks exactly its suffix. Each gap has exponential decay of positive rate, with the reserved spectral exponential for prefixes containing a two-line component. This gives an integrable envelope even when the original heat intervals vary independently.

### Identification of the limit

On a sufficiently far right open strip the weight suppresses all singular powers and the scalar majorant just proved applies. In fact $\Re\eta>3+$ the maximum derivative count on an edge suffices for simple graphs. Parallel edges already give zero. At finite heat intervals use (1) by ordinary integration. Passing to the full heat intervals on the right strip agrees with the original coordinate integral by dominated convergence, since the heat kernels and their derivatives obey the same radial upper bounds. The uniform Gaussian estimates extend the expanded integral holomorphically over $0<\Re\eta<2m$. Increasing $m$ gives compatible continuations by uniqueness.

For real $\eta\downarrow0$, in every term with a chosen extra Gaussian, at least one extra conductance tends to infinity in probability. At fixed original heat parameters its contribution vanishes. Indeed an extra pair constraint either increases a Gaussian eigenvalue without bound or forces a nonzero spectral separation at arbitrarily large conductance. Equivalently one can use the horizontal Gaussian and the fact that two distinct positions have distinct horizontal coordinates almost everywhere. The uniform envelope permits this limit after integration. Only the constant term in the expansion of the differences survives, with all its probability measures integrating to one. This term is precisely the ordinary heat value.

## 3. Relative spheres

Here are details for a normalized link, where the weight in (1) uses the variable $Y$. Fix the first line parameter as the origin, or one bulk vertex on a pure bulk link. All spectral variables are relative to the common value. Use the squared Euclidean norm $Y$ of the remaining coordinates. The sphere form has scaling degree zero when its holomorphic test monomials are included. Allow the coefficient of one angular differential on a line link. These are the unmarked homogeneous shape forms of the [angular proof](../../explore/line-defects/4d-cs-crossing/fourth/variation/limits.md).

Integrate the Cartesian lift against $e^{-Y}dY$, wedging the radial differential in the orientation of increasing radius. Its value equals the integral on the unit sphere by homogeneity. If there are $M$ factors of (1), expansion now inserts $Y^M e^{-(1+\sum u_i)Y}\,dY$. Scale the coordinates by $(1+\sum u_i)^{-1/2}$ and the heat variables by the inverse squared scale. The original form has degree zero with the heat measure included, so this leaves
$$
 (1+\sum u_i)^{-M-1}\prod_i du_i,\qquad
 Y^M e^{-Y}dY
$$
and positive extra conductances $u_i/[(1-h_i)(1+\sum u_j)]$ on the chosen pairs. The first measure has mass $1/M!$.

The envelope argument extends as follows.

* The spectral Gaussian is centered with a unit mass term from $Y$. Wick contractions now pair barred factors with the holomorphic polynomial tests. Every covariance of $t_e\Delta\bar z_e$ with a holomorphic coordinate is bounded by one. It is an edge current for a unit point source and a grounded network, including the mass and all extra conductances. The bound follows by the same threshold argument. Unweighted covariances are bounded by a constant. Thus a strong barred numerator again contributes $\lambda_e^{-2}$. A factor of $dY$ or $Y^M$ contributes only fixed polynomial moments.
* In rotating coordinates the angle differential in an edge carries a horizontal difference, giving one more $\lambda_e^{-1}$. For a prefix component with an internal angle factor this compensates the one extra exterior degree available. In detail, contraction by the relative weighted dilation still vanishes, including on a coefficient with the angle differential removed by contraction. Thus if $a=0$ or $1$ records whether this factor lies inside the component, the bounds are $2h-a\le3v-4$ or $2h-a\le3v+l-2$. The corresponding strong excess increases by $a$. The mass term handles all unconstrained weak variables. Every weak edge has at least two positive powers in logarithmic scale measure even after the angular factor.

The extra conductance limit therefore works as before. On a link all remaining integrals have the polynomial radial weight $Y^M e^{-Y}dY/M!$. By scaling this gives the same value for every $M$. For example replace $e^{-Y}$ by $e^{-aY}$, $a>0$, obtaining $a^{-1}$ times the value at one. Differentiation $M$ times at one is justified by the polynomial bounds. This proves agreement with the heat value smoothed in the radius.

### Recovering the fixed-radius heat value

For completeness, let $F(Y)$ be the link integral on the sphere of squared radius $Y$ with any finite positive heat intervals. Use the Fourier transform of $Y e^{-Y}F(Y)$ extended by zero to the negative half-line. It is the Cartesian integral with radial multiplier $Y e^{-aY}dY$ at $a=1+i\xi$. Its absolute value is bounded by a constant times $|a|^{-2}$ independently of the heat endpoints.

To see the bound, for each heat assignment rotate the positive radial coordinate by $-\arg(a)/4$, keeping the real unit shape. This is an ordinary one-dimensional Gaussian contour change for a polynomial times a decaying exponential. The decay holds on the intervening sector. Then scale the coordinates by $|a|^{-1/2}$ and the heat bounds accordingly. The radial multiplier and differential give $|a|^{-2}$. The real parts of all resulting Gaussian coefficients are at least $1/\sqrt2$ times their positive magnitudes. For the horizontal integrals this suffices directly. For the spectral moments one needs the current bound also at complex coefficients.

After removing a common phase the spectral precision is $D+\omega I$, with $D$ a positive semidefinite sum of incidence squares and $|\omega|=1$, $\Re\omega\ge0$. In dimension $k$ its determinant modulus is at least $2^{-k/2}\det(D+I)$ by diagonalization. For a covariance with row $b_e$ of the incidence matrix, the numerator of $t_e b_e(D+\omega I)^{-1}e_j$ is bounded by $\det(D+I)$. Expand the coefficient linear in $u$ of $\det(D+\omega I+u e_j b_e)$ by Cauchy–Binet. Each summand appends $e_j^t$ and $b_e$ to the same $k-1$ incidence rows in the two determinants. Their values are zero or signed units, since unit rows are also grounded incidence rows. Multiplying by $t_e$ and taking absolute values leaves a subset of the positive basis terms of $\det(D+I)$ containing edge $e$. Unit rows give the unweighted bound as well. Thus the same sector estimate applies after the contour change.

At each fixed $\xi$ the transform converges as the intervals exhaust the positive axis. Its limit is the constant heat value times $a^{-2}$ by scaling for real $a$ and holomorphic continuation. Fourier inversion with the integrable bound gives convergence at $Y=1$ to that value. This step also avoids a possible inference from convergence averaged in radius to convergence on a particular sphere.

## 4. Finite check and scope

The replay enumerates unlabelled bulk graphs, their two line attachments and direct exchanges, then counts actual endpoint orderings. It computes each rank from three grounded integer incidence matrices. Independently it enumerates every possible basis of the barred differential rows and checks the minimum number of forced barred numerator factors for every edge subset. The counts of tests below are per underlying marked-by-line graph before repetitions by chamber order.

| Order | Ordered graphs | Subsets | Unmixed nonempty strong prefixes | Nonempty weak suffixes |
|---|---:|---:|---:|---:|
| 1 | 1 | 2 | 0 | 1 |
| 2 | 2 | 4 | 0 | 3 |
| 3 | 8 | 40 | 15 | 38 |
| 4 | 57 | 848 | 458 | 842 |

The least positive excess is one on each side. Derivatives of the propagators do not decrease it. The comparison covers the unmarked crossing integrals and relative spheres. The [collision analysis](../../explore/line-defects/4d-cs-crossing/fourth/variation/limits.md) treats the extra logarithmic differential, its residue signs and changes to a span gauge separately.

~~~sh
python3 -B notes/reviews/2026-12-13-angular-regularization.py | cmp - notes/reviews/2026-12-13-angular-regularization.json
~~~
