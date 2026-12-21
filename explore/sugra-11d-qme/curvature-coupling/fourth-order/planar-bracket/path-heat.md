# The ordered interval trees at every length

Use the [later-left Wilson prescription](endpoint.md#endpoint-prescription) and the [chamber notation](highest.md). The maximal symmetric word of length $r$ at $\sigma_3^{r-1}$ from these heat graphs equals (1) of the chamber calculation. The graph equality uses the specified interval expansion. Inferring a full analytic line algebra would additionally require the endpoint Ward identity and control of possible local line counterterms.

## Selection and currents

For $L$ probes and $\ell$ bulk cycles the power of $\sigma_3$ before bulk corrections is $\ell+L-1$. The ordered word has $L$ letters. Commuting letters to symmetrize costs at least one length relative to the maximum at the resulting parameter power. Thus at $r\ge2$ only $L=r$, $\ell=0$ and the classical Moyal vertices contribute. Components with fewer than two ghost inputs vanish as in the [square and tree calculation](endpoint.md#endpoint-prescription). The surviving connected tree has $r$ bulk vertices and $2r-1$ edges. Two probes at one vertex give zero by the common barred one-form. Every vertex therefore has exactly one probe, leaving a single path with the external ghosts $p,q$ at its ends. The labelled ghosts fix the path orientation, and the ordered interval has no factorial.

Take $z=[p,q]>0$. Put $h=r-1$. The $h$ path edges point in increasing vertex order with times $s_i$ and currents $I_i$. The $r$ pendant edges point from vertex to probe with times $t_i$ and currents $k_i$. Order the flags at each vertex as incoming, outgoing, pendant. At the first and last vertices the external incoming momenta are $p,q$, respectively. The first two flags have determinant $A_i=[I_{i-1},-I_i]$.

Ground all probes at the same holomorphic location. The response to a unit source at either end has strictly positive vertex potentials by the discrete minimum principle, since each vertex connects to ground and the path is connected. Thus the pendant currents have $x_i,y_i>0$, and conservation gives both unit sums. In particular $A_i>0$. The voltage equations give
$$
 t_i k_i-t_{i+1}k_{i+1}=s_i I_i,\qquad
 t_i A_i=t_{i+1}A_{i+1}=\lambda,\qquad
 s_i=\lambda\frac{[k_i,k_{i+1}]}{A_i A_{i+1}} .
$$
The last two follow by taking determinants with $I_i$ and $k_{i+1}$. This forces strictly increasing slopes. Conversely each point of the chamber and $\lambda>0$ gives exactly one set of positive times by these formulas.

## Heat numerator and orientation

Order the path edges before the pendants. Let $D$ be the forward difference matrix, $(D\tau)_i=\tau_{i+1}-\tau_i$, for the vector $\tau$ of probe times. Use
$$
 C=(1_h,D),\quad M=C\operatorname{diag}(s,t)C^{\mathsf T},\quad
 b=-D\tau .
$$
Here $1_h$ is the identity. Folding the probes to one spatial root gives cycle matrix $C$ and Kirchhoff determinant $\det M$. Write $y_e$ in this paragraph for the two-component current of edge $e$. Its missing-direction vector in real, first barred, second barred order is
$$
 \left((C^{\mathsf T}M^{-1}b)_e/2,\,4y_e^1,\,4y_e^2\right).
$$
Indeed the real differences minimize the heat quadratic form under cycle constraint $b$, and the two barred contractions give the [holomorphic means](../../../../line-defects/m2-fusion/jump.md#the-three-propagators). Exactly $2h$ barred and one real direction are omitted across the edges, since there are $2r$ barred bulk slots and $r+(r-2)$ real bulk and interval slots. There is no real covariance term. Remove the $2h$ factors of $4$ for now.

For time order $(i,\rho,j)$, earliest to latest, let $\varepsilon=\operatorname{sgn}(j,\rho,i)$ where $\rho$ lists the interior labels in time order. Form a square determinant $H$ with edge-major rows, three per edge. Its first $2r-1$ columns are the missing vectors, each supported on its own edge. Next put the bulk incidence matrix (tail minus head) tensored with $1_3$, in vertex order. Last put one column for each interior probe in order $\rho$, with $-1$ on the corresponding real pendant row. This is the geometric differential-form evaluation. Its sign relative to the Wick component evaluation is
$$
 (-1)^{\binom{r+1}2}\varepsilon .                              \tag{1}
$$

To check (1), each flag has a list of form directions of parity $d$, with coefficient of parity $1-d$. The [edge rule](endpoint.md#heat-integral-and-signs) agrees with the wedge of differences since for complementary lists of lengths $l,l'$ with $l+l'=2$, $l(1+l')$ is even. There are two pendant tails of degree two and $r-2$ of degree one. At the path edge after vertex $n$, the head degree equals the number of endpoint probes among vertices $1,\ldots,n$, by induction from the first vertex. Thus exactly the $|i-j|$ path edges between the endpoint probes have both masks odd. In total $r-2+|i-j|$ edge pairs have both masks odd, and $|i-j|-1$ vertices have three odd masks.

Let $S$ list probe heads in later-left order, then the bulk flags, and $B$ list edge pairs followed by $p,q$. For a permutation from $S$ to $B$ the difference of coefficient and mask inversion counts modulo two is
$$
 \operatorname{inv}(S\to B)+
 \sum_{\mathrm{flags}\ f}d_f\big(\operatorname{pos}_S f+\operatorname{pos}_B f\big),
$$
since each inversion contributes $1+d_f+d_g$. Use positions starting at one. The $B$ weight is $r-2+|i-j|$ modulo two. The probe part of $S$ gives $\binom r2-1$. At vertex number $v+1$, add the local sign exponent $\sum_{\mathrm{flag\ pairs}\ l<m}d_l(1+d_m)$ for moving coefficients before forms. Its sum with the vertex position weight is $r+3v+1$ plus the indicator of three odd masks, modulo two. Hence the total position and local correction is $r$ modulo two. The geometric column order moves probes after the bulk and reverses them, giving $r(r-2)+\binom{r-2}2$ more inversions of odd masks. The net correction beyond the ordinary permutation is $\binom{r-2}2$. Reversing the interior labels in the ordinary permutation cancels this. Finally putting the $n$-th probe head after its pendant tail in natural label order crosses $3n$ bulk flags, starting with the last probe. Moving whole pairs is even. This gives (1).

Move bulk columns of $H$ to the front with sign $(-1)^r$ and put pendant rows first with even sign. Eliminate the identity block. The remaining rows are $C\otimes1_3$ applied to the missing vectors and interval variations. Grouping real rows before the barred rows is even. The holomorphic block $K$ has columns $C_{\cdot e}\otimes y_e$. It kills the time vector $(s,t)$ by the voltage equations. Delete the first pendant column and interleave path $i$ with pendant $i+1$. This leaves a block lower triangular matrix with diagonal determinants $[I_i,k_{i+1}]=A_{i+1}$. The radial column $(s,t)$ in first position thus gives sign $(-1)^{h+\binom h2}=(-1)^{\binom r2}$ from the deleted column and shuffle. The real part of that column is $b/2$, and the interval columns are $\partial_\rho b$. For endpoints $0,1$,
$$
 \det[b,\partial_\rho b]=\varepsilon .
$$
This follows by adjoining the constant vector to $[\tau,\partial_\rho\tau]$ and taking consecutive differences, or by replacing $\tau$ by the latest unit vector modulo interior columns. Therefore the sign of $H$ is $(-1)^{r+\binom r2}\varepsilon$, cancelling (1). The coupling, Wilson expansion and move to the right-hand side give $(-1)^h(-1)^{r-2}(-1)=+1$.

## Measure and order sum

The deleted-column identity and $t_1=\lambda/A_1$ give $|\det H|=\prod_i A_i/(2\lambda)$ at endpoint separation one. Differentiating the voltage equations, with path currents $I$ as independent variables, gives
$$
 K\,d(s,t)=-(M\otimes1_2)dI,\qquad
 |\det H|\,d^h s\,d^r t
 =\frac{\det(M)^2}{2\lambda}\,d\lambda\prod_{i=1}^h d^2I_i .
$$
Indeed $\partial_\lambda(s,t)=(s,t)/\lambda$ at fixed currents and the deleted-column minor has magnitude $\prod_{i>1} A_i$. Changing path currents to chamber coordinates supplies $z^h$. The vertex volumes, heat denominators, barred factors and coupling magnitudes combine as
$$
 \frac{4^{r-(2r-1)+2h}(4\pi^2)^h}{(4\pi)^{5h/2}}=(4\pi)^{-h/2}.
$$
The heat denominator $\det(M)^{5/2}$ leaves $\det(M)^{1/2}$ in the denominator. Write $M=\lambda\bar M$ with $\bar M$ independent of scale. The remaining measure at fixed chamber point is
$$
 \frac{e^{-b^{\mathsf T}\bar M^{-1}b/(4\lambda)}}
      {(4\pi\lambda)^{h/2}\sqrt{\det\bar M}}\,
 \frac{d\lambda}{2\lambda}\,d^{h-1}\tau .
$$
The map $b/\sqrt{\lambda}$ has Jacobian $\lambda^{-h/2}/(2\lambda)$ by the interval determinant. The $r!$ time cells cover $\mathbb R^h$ once up to ties. In fact the differences determine the probe times up to translation, and setting the earliest to zero and the latest to one fixes translation and scale. The resulting Gaussian integral is one. In maximal length the ordered words all have the same symmetric symbol, giving exactly [the chamber formula](highest.md). Scaling all heat times by the squared physical separation gives the same calculation at arbitrary separation. The absolute Gaussian measure has mass one and polynomial moments of currents are bounded on the chamber, so the upper heat windows disappear by dominated convergence after removing the lower cutoff at separated endpoints.

For a fixed order, retain its Gaussian probability before symmetrizing. If $L$ takes consecutive path differences to consecutive time-order differences, the covariance in those differences is $2L\bar M L^{\mathsf T}$. The weight is its positive orthant probability. In particular at four probes, with $\rho_{ij}$ the three pairwise correlations, the weight is
$$
 \frac18+\frac{1}{4\pi}
 \sum_{\substack{1\le i<j\le3\\\mathrm{gap\ pairs}}}\arcsin\rho_{ij}.
$$
Expand the three positive indicators as half of one plus the sign. Odd terms vanish by reversal. Each pair of signs has mean $2\arcsin(\rho_{ij})/\pi$ by the angle between their normals in a standard Gaussian plane.

Run `python3 -IB path_heat.py | cmp - path_heat.log` with python-flint. The [component replay](path_heat.py) independently contracts form slots and evaluates the incidence determinant at an exact positive chamber point for every time order at lengths two through six.
