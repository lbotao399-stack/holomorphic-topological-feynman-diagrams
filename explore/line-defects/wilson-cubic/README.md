# A cubic bulk vertex on three Wilson lines

In four-dimensional Chern–Simons theory on $\mathbb R^2\times\mathbb C$, the first connected coefficient touching three separated straight Wilson lines is of order $\hbar^2$. There is one graph with a cubic bulk vertex and one endpoint on each line. Three further pairs of graphs have two propagators and both possible orders on the line carrying two endpoints. We integrate the cubic graph for arbitrary pairwise transverse directions, offsets, and distinct complex spectral parameters. Its dependence on the offsets cancels precisely the order-dependent part of the two-propagator graphs. A separate calculation treats two parallel lines, their full transverse Fourier response and their collision. [Parallel lines and Fourier kernel](parallel.md) · [Costello–Witten–Yamazaki, §§4–5](https://arxiv.org/abs/1709.09993)

## Three transverse directions

On line $i$, let $v_i$ be its oriented unit tangent and $n_i$ the result of a counterclockwise rotation of $v_i$ by $\pi/2$. For $X=(x,y)$ in the topological plane let $b_i=n_i\cdot X-c_i$ be the signed distance to that line. Its spectral coordinate is $z_i$. Integration of (4.5) along the line gives the rotated one-form of (5.4),

$$
P'_i=\frac{2(\bar z-\bar z_i)\,db_i-b_i\,d\bar z}
 {4(b_i^2+|z-z_i|^2)^{3/2}},
\qquad
m_i=\frac{b_i}{\sqrt{b_i^2+|z-z_i|^2}},
\qquad
P'_i=\frac{dm_i}{2(z-z_i)}\pmod{dz}.
$$

Indeed the tangent integral of $(s^2+b_i^2+|z-z_i|^2)^{-2}$ is $\pi/[2(b_i^2+|z-z_i|^2)^{3/2}]$. Write $c_{ij}$ for the trace-dual quadratic color on tensor factors $i,j$, or the quadratic color for the supplied invariant form. In the cyclic order $1,2,3$ the cubic color is $[c_{12},c_{13}]$. Multiplying by its color and by $\hbar^2$, the scalar integral below has the sign of the bulk vertex (5.1) and the parallel-line insertion (5.7). Use increasing endpoint order for products along each oriented line. [One-exchange sign](../4d-cs-crossing/README.md#one-exchange-including-topological-fourier-momentum)

For each cyclic triple $(i,j,k)$ define
$$
F(z)=\int_{\mathbb R^2}m_i\,d_Xm_j\wedge d_Xm_k ,
$$
where $d_X$ differentiates along the real plane. All three expressions agree. Their pairwise differences integrate $d_X(m_i m_j\,d_Xm_k)$, up to sign. On rectangles in $(b_j,b_k)$ only the sides $b_j=\pm R$ contribute to that boundary integral. At fixed $b_k$, $m_i m_j$ has the same limit on both sides because $b_i$ is affine in $b_j$ with nonzero slope. The positive measure $|\partial_{b_k}m_k|db_k$ has mass two. Dominated convergence gives zero boundary difference and $|F|\le4$.

Differentiation in $\bar z$ and integration by parts in $X$ give the coefficient of $dx\wedge dy\wedge d\bar z$ in $dm_1\wedge dm_2\wedge dm_3$. The boundary terms vanish since $\partial_{\bar z}m_j$ on the sides $b_j=\pm R$ tends to zero as $R^{-2}$, and likewise for $k$. With $d^2z=(\mathrm i/2)dz\wedge d\bar z$, the cubic scalar is

$$
\frac{\mathrm i}{2\pi}\int dz\wedge P'_1\wedge P'_2\wedge P'_3
=\frac1{8\pi}\int_{\mathbb C}
 \frac{\partial_{\bar z}F(z)}{\prod_{i=1}^3(z-z_i)}\,d^2z
=-\frac18\sum_{\substack{(i,j,k)\\\mathrm{cyclic\ lines}}}
 \frac{F(z_i)}{(z_i-z_j)(z_i-z_k)}.
$$

To justify the residues, $\int |\partial_{\bar z}m_i|\,db_i=1$ and $\int (\partial_{b_i}m_i)\,db_i=2$. Near $z_i$, in a term differentiated in $\bar z$ on line $i$, use coordinates $(b_i,b_k)$ and bound $\partial_{b_j}m_j$ by $1/|z-z_j|$. A term differentiated on $j$ or $k$ has bounded $\bar z$ derivative and both other plane derivatives have finite mass. The resulting singularity is at most a constant times $|z-z_i|^{-1}$. At infinity the $\bar z$ derivative is bounded by a constant times $|z|^{-1}$ and the three propagator denominators in the residue integral provide $|z|^{-3}$. In $F(z_i)$ one may take $m_i=\operatorname{sgn}(b_i)$ under the two integrable plane derivatives. Stokes' theorem on a punctured disk now gives the displayed residues, with vanishing outer boundary.

## The ordered exchanges

Let $s_{ij}$ be the oriented coordinate of the intersection with $j$ on line $i$, measured from $c_i n_i$. Put $\sigma_{ij}=\operatorname{sgn}\det(v_i,v_j)$. After integrating the exchange over line $j$, its scalar on line $i$ is $\sigma_{ij}/(z_i-z_j)$ times a probability distribution centered at $s_{ij}$. For its width $A=|z_i-z_j|/|n_j\cdot v_i|$ the density in the centered coordinate $s$ is

$$
\frac{A^2}{2(s^2+A^2)^{3/2}}.
$$

Use $B=|z_i-z_k|/|n_k\cdot v_i|$ for the second width and $\delta=s_{ik}-s_{ij}$ for the distance between the centers. Write $p_i$ for the probability that the $ij$ endpoint precedes the $ik$ endpoint. Its derivative in $\delta$ is the convolution of the two displayed densities. Combining the denominators with the Feynman parameter $u$, and integrating the common coordinate, gives, with $v=u(1-u)$ and $D=uA^2+(1-u)B^2$,

$$
\begin{aligned}
\frac{dp_i}{d\delta}
 &=\frac{3A^2B^2}{4}\int_0^1\frac{\sqrt v}{(D+v\delta^2)^{5/2}}\,du,\\
p_i
 &=\frac12+\frac{A^2B^2\delta}{4}\int_0^1
 \frac{\sqrt v\,(3D+2v\delta^2)}{D^2(D+v\delta^2)^{3/2}}\,du .
\end{aligned}
$$

The integration constant follows by reflection at coincident centers. To calculate $F(z_i)$, use the two independent variables $b_j,b_k$ with probability measures $dm_j/2,dm_k/2$ at $z=z_i$. Their endpoint coordinates along line $i$ are $s_{ij}+b_j/(n_j\cdot v_i)$ and $s_{ik}+b_k/(n_k\cdot v_i)$. Subtracting these coordinates gives the sign identity

$$
\operatorname{sgn}\det(n_j,n_k)\operatorname{sgn}(b_i)
=\sigma_{ij}\sigma_{ik}
 \operatorname{sgn}\left(s_{ik}+\frac{b_k}{n_k\cdot v_i}
                        -s_{ij}-\frac{b_j}{n_j\cdot v_i}\right).
$$

It follows directly by writing $X=c_i n_i+s v_i+b_i n_i$ in both signed distance equations. Thus $F(z_i)=4\sigma_{ij}\sigma_{ik}(2p_i-1)$. The cubic and the two-exchange contributions for this common line add as follows, with common factor $\hbar^2\sigma_{ij}\sigma_{ik}/[(z_i-z_j)(z_i-z_k)]$:

$$
-\left(p_i-\tfrac12\right)[c_{ij},c_{ik}]
+p_i c_{ij}c_{ik}+(1-p_i)c_{ik}c_{ij}
=\tfrac12(c_{ij}c_{ik}+c_{ik}c_{ij}).
$$

The full coefficient touching all three lines is the sum of these last expressions with their factors over the three cyclic triples. The cyclic commutators agree by invariance of the color pairing. Counting line endpoints and bulk cubic vertices gives their sum as four at this order. Three distinct lines need at least three endpoints, which exhausts the two cases above.

## Direct four-dimensional integral

For an independent integration, let $\alpha_i\ge0$ be the three Feynman parameters of total one, and $\Delta_{ij}=\det(n_i,n_j)$. Write $c=\Delta_{23}c_1+\Delta_{31}c_2+\Delta_{12}c_3$, the signed combination of the offsets. The weighted plane quadratic form has matrix $G$ and the spectral Gaussian is centered at $Z$,

$$
G=\sum_{\substack{i=1,2,3\\\mathrm{lines}}}\alpha_i n_i n_i^{\mathsf T},
\qquad
\det G=\sum_{\substack{i<j\\\mathrm{line\ pairs}}}\alpha_i\alpha_j\Delta_{ij}^2,
\qquad
Z=\sum_{\substack{i=1,2,3\\\mathrm{lines}}}\alpha_i z_i .
$$

At the plane minimum $\sum_i\alpha_i b_i n_i=0$, while $\sum_{\mathrm{cyclic}}\Delta_{jk} b_i=-c$. These fix $b_i=-c\,\alpha_j\alpha_k\Delta_{jk}/\det G$. The remaining constant in the Gaussian is
$$
\frac{c^2\alpha_1\alpha_2\alpha_3}{\det G}
+\sum_{\substack{i<j\\\mathrm{line\ pairs}}}\alpha_i\alpha_j|z_i-z_j|^2.
$$
Denote this positive quantity by $D$ in the following integral. Each numerator term of the original wedge contains $b_i(\bar z-\bar z_j)(\bar z-\bar z_k)$. Its centered part integrates to zero by oddness in $X$ and rotation in the complex plane. The original factor $-1/(16\pi)$ multiplies $\pi^2\Gamma(5/2)/\Gamma(3/2)^3=6\pi$ from the scale and the four Gaussian coordinates. The resulting scalar equals

$$
\frac{3c}{8}\int_{\alpha_i\ge0,\ \sum_i\alpha_i=1}
 \frac{\sqrt{\alpha_1\alpha_2\alpha_3}
  \displaystyle\sum_{\substack{i<j\\\mathrm{line\ pairs}}}
  \alpha_i\alpha_j\Delta_{ij}^2(\bar Z-\bar z_i)(\bar Z-\bar z_j)}
 {(\det G)^{3/2}D^{5/2}}\,d\alpha_1\,d\alpha_2 .
$$

For the unit tangents $(1,0),(0,1),(3/5,4/5)$, offsets $(0,0,1)$ and spectral parameters $(0,1,2)$, both calculations put the cubic scalar strictly between $-76/1000$ and $-75/1000$. The residue calculation encloses it in $[-75669,-75555]/10^6$, and the direct integration gives $[-75692,-75533]/10^6$. In the latter, the six orderings of the parameters have ratios $1:x:xs^2$ for $0\le x,s\le1$. The common powers of $x$ cancel against the Jacobian. The normalized determinant and weighted spectral variance are bounded below by $\Delta_{ij}^2$ and $|z_i-z_j|^2$ on each chart, where $i,j$ are its first two labels. The replay bounds the second derivatives on each closed cell by outward-rounded interval arithmetic and integrates the midpoint remainder. Concurrent lines give zero in both formulas. [Independent integrals and original ordered colors](three_lines.py)

Run from the repository root with SymPy and python-flint.

~~~sh
python3 explore/line-defects/wilson-cubic/three_lines.py
python3 explore/line-defects/wilson-cubic/parallel.py
~~~
