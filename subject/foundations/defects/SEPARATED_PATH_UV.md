# Exact UV-face integrals for separated holomorphic paths

This note extends the fixed-vertex UV limit of [the mixed formula](../unified/UNIFIED.md#5-open) on a specific family. It uses the normalized heat forms and integrated-coordinate orientation of [DEFECT.md](DEFECT.md). It treats UV **faces of a Schwinger box**, not the full positive-time volume integral used in the separate [curve-chain calculation](../../../explore/line-defects/curve-chain/README.md). There are no image propagators, antiholomorphic vertex sources, or contact distributions in the theorem.

## Setup

Let \(N\ge2,\ H=N-1\). Take a path with edges \(e=1,\ldots,N\) oriented from vertex \(e-1\) to vertex \(e\), in that order, in \(\mathbb C^H\). Fix vertices \(0,N\) at \(a,b\), with their differentials zero. Integrate vertices \(i=1,\ldots,H\), and insert \(\exp(\sum_i\lambda_i\cdot z_i)\), using the complex bilinear source pairing. Order the complex directions \(1,\ldots,H\). Let
\[
s=\sum_e t_e,\quad q_e=t_e/s,\quad p_i=\sum_{e\le i}q_e,\quad
\Delta=a-b,\quad \rho=\sum_{c=1}^H|\Delta^c|^2,\quad
\Lambda_{ci}=\lambda_i^c,\quad \nu_i=\lambda_i\cdot\Delta,\quad C=\sum_i\lambda_i\cdot a.
\]
Use the heat region \([\varepsilon,L]^N\) for \(0<\varepsilon<L\), with the union of its lower faces oriented by the **opposite of the outward boundary orientation**, as in the local UV convention of the mixed formula. The analogue with total-resistance cutoff is stated below. Define the fixed orientation sign
\[
\varsigma=(-1)^{\binom H2(\binom N2+H)}.
\]

## Exact Gaussian and closed form

Completing the square on the path is equivalent to taking independent complex increments of precisions \(1/t_e\) conditional on their sum. Their covariance is \(s(\delta_{ef}q_e-q_eq_f)\) in each direction. Thus the mean of \(z_i\) before the source is \(a-p_i\Delta\), whereas the mean anti-holomorphic edge current with the source is
\[
J^c_e=\frac{\bar\Delta^c}{s}+\sum_i\lambda_i^c(p_i-{\boldsymbol 1}_{e\le i}).
\]
For example the covariance of the forward increment conjugate with \(z_i\) is \(s q_e({\boldsymbol 1}_{e\le i}-p_i)\); the propagator uses the negative of that forward increment. The normalized scalar Gaussian and heat prefactors together give \(s^{-H}\exp(C-\nu\cdot p-\rho/s)\). There are no centered anti-holomorphic pairings, including when additional current words are inserted. The incidence block per direction has columns with entries \(-1,+1\) in rows \(i,i+1\), so the determinant of \([B_b^T;\mathbf 1^T]\) is \((-1)^H N\) and \(\det(B_b^TB_b)=N\); append the \(-J_e^c\,dt_e\) terms and put the integrated differentials first. The product of the incidence signs and the \(H\) minus signs is \((-1)^{H(H+1)}=1\). Regrouping directions from the edge-ordered wedge gives \((-1)^{\binom N2\binom H2}\), and gathering the \(H\) blocks of \(H\) integrated coordinates gives \((-1)^{H\binom H2}\). This gives exactly the sign displayed above. Finally
\[
\sum_e J^c_e\,dt_e=\bar\Delta^c\,ds/s-s\sum_i\lambda_i^c\,dp_i .
\]
The pushed-forward unweighted \(H\)-form, after setting the endpoint differentials to zero, is
\[
\Omega=\varsigma e^{C-\nu\cdot p-\rho/s}
  \bigwedge_{c=1}^H\left(\bar\Delta^c\,\frac{ds}{s^2}-\sum_i\lambda_i^c\,dp_i\right).
\tag{1}
\]
A finite original holomorphic current word multiplies (1) by the corresponding product of the displayed \(J_e^c\).

The **unweighted** form is closed. In a direction with \(\Delta^c\ne0\), its directional factor including the direction's part of the exponential is
\[
(\Delta^c)^{-1}\,d\exp\!\left(\sum_i\lambda_i^c(a^c-p_i\Delta^c)-|\Delta^c|^2/s\right).
\]
The weights of this identity multiply to (1) on a dense set of endpoint data, and closure extends by continuity to zero individual separations, including \(a=b\). Consequently Stokes equates the UV-face integral to the integral over the upper faces, with outward orientation on the latter. No joint boundary or omitted corner term is needed: the form is smooth on the closed box at \(\varepsilon>0\).

## The finite Schwinger box, unweighted

On upper faces set \(m=\max_e q_e,\ s=L/m\). At a unique maximizing \(q_j\), the upper face pulls back to
\[
\varsigma\det\!\left(\Lambda+\bar\Delta(\nabla_p q_j)^T/L\right)
 e^{C-\nu\cdot p-\rho q_j/L}\,d^Hp
\]
in positive ordered-simplex coordinates. Indeed \(ds/s^2=-dq_j/L\), and the sign of the upper-face orientation relative to \(dp_1\wedge\cdots\wedge dp_H\) is \((-1)^H\), cancelling the \(H\) minus signs in the directional forms. This can also be checked from \(\det \partial(t_1,\ldots,t_N)/\partial(s,p)=(-1)^H s^H\).

Here is an exact finite sum for the integration. Partition the angular simplex by the \(N!\) permutations \(\pi\) ordering the \(q_e\)'s. In each chamber set \(j=\pi_N\), and use the uniform vertex \(u\) and vertices \(v_k\), \(1\le k\le H\), uniform on the \(k\) largest positions. For \(\alpha=\varepsilon/L\), the remaining lower bounds \(q_e\ge\alpha m\) replace \(v_k\) by \(\widetilde v_k=u+\tau_k(v_k-u)\), where
\[
\tau_k=\frac{k(1-\alpha)}{k(1-\alpha)+N\alpha}.
\]
To see this, on the ray \(u+\tau(v_k-u)\) the smallest and largest coordinates are \((1-\tau)/N\) and \((1-\tau)/N+\tau/k\); the plane \(q_{\min}=\alpha q_{\max}\) is linear on this chamber. It cuts precisely the \(H\) edges adjacent to \(u\). The resulting simplex has Jacobian \((\prod_k\tau_k)/N!\) from the standard simplex. The denominator is \(N!\) because permutations have unit absolute Jacobian and partition the full simplex equally. Let \(F(q)=C-\nu\cdot p(q)-\rho q_j/L\) on this chamber. Its contribution equals
\[
\frac{\varsigma\prod_k\tau_k}{N!}
\det\!\left(\Lambda+\bar\Delta(\nabla_p q_j)^T/L\right)
\exp[F(u),F(\widetilde v_1),\ldots,F(\widetilde v_H)].
\tag{2}
\]
The last factor is the exponential divided difference. At pairwise distinct nodes \(f_i\) it is \(\sum_i e^{f_i}/\prod_{k\ne i}(f_i-f_k)\); use its continuous confluent value for repetitions. The identity follows by integrating \(e^{\sum_i f_i q_i}\) over the standard simplex, or by applying its power series and the monomial simplex formula. Coordinates \(\nabla_p q_j\) in (2) have entries \(\delta_{i,j}-\delta_{i+1,j}\).

The UV limit at fixed \(L\) takes each \(\tau_k\) to one, in a finite sum. The subsequent \(L\to\infty\) removes the \(1/L\) pieces and yields
\[
\varsigma\,\det\Lambda\, e^C
 \exp[-\textstyle\sum_{i=1}^H\nu_i,-\sum_{i=2}^H\nu_i,\ldots,-\nu_H,0].
\tag{3}
\]
For a total-resistance upper cutoff instead, \(s=L\) on the upper face and \(q_e\ge\varepsilon/L\). Stokes then gives \(\varsigma\det\Lambda\int e^{C-\nu\cdot p-\rho/L}\,d^Hp\) over that single truncated simplex. At \(\varepsilon\downarrow0\) this is (3) times \(e^{-\rho/L}\). The finite upper cube cutoff and the finite total cutoff are not interchangeable. At \(N=2\) the exact cube value simplifies to
\[
e^{-|\Delta|^2/(L+\varepsilon)}
\frac{e^{\lambda(a-\varepsilon\Delta/(L+\varepsilon))}
      -e^{\lambda(a-L\Delta/(L+\varepsilon))}}{\Delta},
\]
with the divided-difference convention when \(\Delta=0\).

## Separated UV limit with any finite holomorphic current word

Assume now \(\rho>0\). Write the word product as \(\sum_{j=0}^{M}s^{-j}P_j(p)\), with \(P_j\) angular polynomials and \(M\) no larger than the word length. The coefficients of (1) times the word, in Schwinger times on the lower faces, have a bound of a fixed polynomial in \(1/s\) times \(e^{-\rho/s}\): this follows directly from \(dp_i=s^{-1}\sum_e(\boldsymbol 1_{e\le i}-p_i)dt_e\). At finite \(L\) the coefficient bounds are uniform in \(\varepsilon\) and on compact sets of separated endpoints and sources. Extend by zero on the excluded face patches, use dominated convergence, and move each lower face to \(t_e=0\). For fixed positive \(s\) its angular facet has dimension \(H-1\). Exactly one \(ds/s^2\) term is necessary in (1). With the angular boundary of \(\{0\le p_1\le\cdots\le p_H\le1\}\) given its outward orientation in \(p\), the limiting integral is
\[
\varsigma\int_{\partial\Delta_H}
 e^{C-\nu\cdot p}
 \left(\sum_{c=1}^H(-1)^c\bar\Delta^c
    \bigwedge_{d\ne c}\sum_i\lambda_i^d\,dp_i\right)
 \sum_{j=0}^{M}P_j(p)\,\rho^{-j-1}
       \Gamma(j+1,\rho\,m/L).
\tag{4}
\]
Here \(\partial\Delta_H\) denotes the oriented boundary in cumulative coordinates, not the endpoint displacement. The sign follows from \((-1)^H ds\wedge d^Hp\) in the time volume and the use of inward orientation on the lower faces; moving the sole radial component out of row \(c\) gives \((-1)^c\). The scale integral in (4) is exactly
\[
\int_0^{L/m}e^{-\rho/s}s^{-j-2}\,ds=\rho^{-j-1}\Gamma(j+1,\rho m/L).
\]
The angular integral is elementary in the sense of finite exponential divided differences and their derivatives. For integer \(j\ge0\), the incomplete gamma is \(j!\,e^{-x}\sum_{k=0}^{j}x^k/k!\); subdivide each facet by ordering the remaining increments, on which \(m\) is affine, and use the polynomial-exponential simplex integral (multiplication by an angular monomial equals exponent-parameter differentiation). At \(L=\infty\) replace \(\Gamma(j+1,\rho m/L)\) by \(j!\); the angular domain stays compact and the limit is dominated. This is an iterated \(\varepsilon\downarrow0\), \(L\to\infty\) result. No claim is made about the coincident-point distribution of (4), other graph topologies, real directions, curved defects with integrated coordinates along the curve, or the full nonlocal time volume.

## Replay

Run: python -B subject/foundations/defects/check_separated_path_uv.py

The two numerical routes are the finite chamber formula and direct quadrature on the original lower faces using dense grounded-Laplacian Gaussian elimination and incidence cofactors, without the path circuit formula. The program also checks the one-dimensional endpoint primitive and three weighted separated limits. The proof is analytic; the replay is a cross-check and not its premise.
