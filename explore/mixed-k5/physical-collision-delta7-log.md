# Exact physical δ⁷ logarithm of the centered canonical mixed K5 collision tube

Scope: the true elliptic angular deficit (replacing \(J\) by one), with the actual canonical hyperbolic moving factors and all original site profiles. The tube uses two equal geodesic disks of radius \(\delta\) centered on the retained \(x\). The full center is also integrated. The overall normalization is \(128\sqrt\pi I_0\) where the known \(I_0=\int W_0(x)dA_x\) is the positive finite diagonal site mass. No assertion about the complement of this collision tube is made.

## 1. Uniform third angular logarithm, before and after the moving factors

Use \(T=h_{xy}+h_{xu}\), \(d=h_{yu}\), \(L=T+d\), \(a=1-e^{-2d}\), \(b=1-e^{-L}\), and \(\lambda=a/b,\ c=1-\lambda/2\). For physical triangles \(0\le d\le T\), \(\lambda\in[0,1]\). In the exact angular residual representation after the elementary \(m=1\) term, the factor integrating against \((1+b/x)^{-3/2}\) is
\[
 H_\lambda(x)=\frac{\lambda^2}{2(1+\sqrt{1+\lambda x})^2(1+x)}
      =h_0+h_1x+O(x^2),\quad
 h_0=\lambda^2/8,\quad h_1=-h_0(1+\lambda/2).
\]
The expansion is uniform on \(0\le x\le1\). Subtract \(h_0+h_1x\) on this interval from \(H_\lambda\); its residual is \(O(x^2)\) at zero and \(O(x^{-1})\) at infinity. Subtract the first-order kernel correction \(-3b/(2x)\) before isolating the new logarithm. For the constant part on \([0,1]\), the previous boundary-layer constant gives the linear logarithm and finite part with remaining \(O(b^2)\); indeed the scaled kernel difference at large \(u\) is \(-3/(2u)+O(u^{-2})\). For the linear part,
\[
 \int_0^1x\{(1+b/x)^{-3/2}-1+3b/(2x)\}\,dx
    =\frac{15}{8}b^2\log(1/b)+O(b^2)
\]
by scaling \(x=bu\): its integrand after scaling is \(15/(8u)+O(u^{-2})\) at infinity, and integrable at zero. For the residual \(O(x^2)\), the difference after first-order kernel correction costs \(O(b^2)\) by splitting at \(b\) and \(1\) and using the bound \(O((b/x)^2)\) on \(x\ge b\). This proves uniformly that the new angular \(b^3\log(1/b)\) coefficient is
\[
 \frac{15}{16}c-\frac{15}{128}\lambda^2(1+\lambda/2).
\]
The first term comes from the elementary \(m=1\) branch, whose logarithm is \((1-b)^{-3/2}\log(1/b)/2\) in \((1-J)/b\); the other term is \(15h_1/16\) after the residual prefactor \(1/2\). The finite \(b\) and \(b^2\) coefficients are the independently proved \(F,G\), with \(O(b^3)\) error after the new log term.

For clarity the entire angular logarithmic multiplier through cubic order is the polynomial
\[
 \frac b2-\frac a4+\frac34 b^2-\frac38 ab-\frac3{32}a^2
 +\frac{15}{16}b^3-\frac{15}{32}ab^2-\frac{15}{128}a^2 b-\frac{15}{256}a^3.
\]
Substituting the exponential expansions in \(L,d\) gives respectively
\[
 \frac T2,\quad \frac{T^2}2+\frac{Td}4-\frac{d^2}8,\quad
 \frac{-6d^3-3d^2 T+24dT^2+26T^3}{96}.
\]
The factor \(e^{-T-d/2}\) then changes the last two multipliers to
\[
 -\frac{d^2}{8},\qquad \frac{T(3d^2+2T^2)}{96}
\]
respectively. The replacement of \(\log(1/b)\) by \(\log(1/L)\) only adds analytic finite-order terms, since \(b/L\) is positive analytic at zero.

In converting the finite coefficients, \(F''(\lambda)\) exists for \(\lambda>0\) and obeys \(O(1+|\log\lambda|)\) uniformly: differentiating the positive residual formula gives
\(\frac18\int_0^\infty dx/[(1+x)(1+\lambda x)^{3/2}]\).
The argument change from \(\lambda\) to \(2d/L\) is \(O((2d/L)L)\), so its Taylor error in the \(bF\) term is uniformly \(O(L^3)\), including \(\lambda=0\) by continuity. The finite \(G\) is Lipschitz on \([0,1]\): in its residual integral, differentiation of \(H_\lambda-h_0/(1+x)\) is \(O(x)\) on \([0,1]\) and \(O(1/x)\) for \(x\ge1\), uniformly in \(\lambda\). The latter follows directly from the explicit \(H_\lambda\), since its square-root denominator and its logarithmic derivative with respect to the dilation \(\lambda x\) are bounded. Hence the existing physical finite coefficients through order \(L^2\) are unaltered and the error after including the cubic log is \(O(L^3)\). This justifies isolating an actual \(\delta^7\log\) term, not just computing a formal polynomial.

## 2. Geometry and site profiles in the centered tube

Write \(y=\exp_x(\delta A), u=\exp_x(\delta B)\), \(A,B\in\mathbb D\), and now \(T_0=|A|+|B|,\ d_0=|A-B|\). The angular plus moving part contributes
\[
 \int_{\mathbb D^2}\frac{T_0(3d_0^2+2T_0^2)}{96}\,dA\,dB
   =\frac{5\pi^2}{48}
\]
to the coefficient, using normalized moments
\(\mathbb E[T_0d_0^2]=22/15\), \(\mathbb E[T_0^3]=14/5\).
Their elementary proof averages the relative cosine to zero and uses
\(\mathbb E|A|^k=2/(k+2)\).

The hyperbolic area gives the known curvature logarithm \(+11\pi^2/90\) from its \(\delta^2\) term times the leading \(T_0/2\) logarithm. No cross-distance correction contributes to this log: at fixed exact \(T=\delta T_0\) the true deficit is uniformly Lipschitz in \(d\) by the exact derivative identity in the curvature proof. Since the hyperbolic change of cross distance is \(O(\delta^3)\), its angular change is \(O(\delta^3)\) with no logarithm; the change of moving factor is smaller still when multiplied by the deficit. This is uniform on all relative directions.

For the original site profiles, the geodesic point reflection across \(x\) on the hyperbolic plane preserves \(T,d\) and both disks, so integrating the first normal-coordinate profile variation against the exact distance kernel gives zero. At second order the mixed product of the two first profile gradients also integrates to zero in the leading logarithm, since \(T_0\) depends only on the two radial lengths. The radial angular average of the remaining Hessian terms gives
\[
  \frac{11\pi^2}{120}
  \left\langle
      \frac{\Delta w_y}{w_y}+\frac{\Delta w_u}{w_u}
  \right\rangle_0 ,
 \qquad \langle f\rangle_0=I_0^{-1}\int W_0 f\,dA .
\]
Indeed the normal Taylor coefficient at each site is one half of its relative Hessian, directional average gives another factor \(1/2\), and the leading log multiplies \(T_0/2\); \(\mathbb E[T_0|A|^2]=11/15\).
Site Taylor errors are uniform globally relative to \(W_0\): hyperbolic Busemann functions have unit gradient and \(\nabla^2\beta=g-d\beta\otimes d\beta\), hence bounded third covariant derivatives by differentiating this identity. Thus the profile products have uniform relative Taylor remainder \(O(\delta^3)\). Multiplying with the angular deficit and integrating the finite \(I_0\) maintains an \(O(\delta^7)\) error after inclusion of the cubic log.

## 3. Exact site average with no new center integral

Let \(\beta_i\) be the three unit anchor Busemann functions, with \(\Delta\beta_i=1\), and let \(B_i=(7/2,7/2,3)\) be the diagonal profile exponents, of total \(10\). Set
\(X_{ij}=(1-\langle\nabla\beta_i,\nabla\beta_j\rangle)/2\).
Using cutoff integration by parts,
\[
 0=\int\operatorname{div}(W_0\nabla\beta_i)dA
   = I_0\left[1-10+2\sum_{j\ne i}B_j\langle X_{ij}\rangle_0\right].
\]
To justify removing the cutoff, \(W_0\) is integrable, \(\nabla\beta_i\) is bounded, and compact cutoffs with bounded gradient have error supported only on the vanishing \(W_0\) tail. The three linear equations uniquely give \(\langle X_{12}\rangle_0=36/49\) for the two opposite anchors and \(\langle X_{13}\rangle_0=\langle X_{23}\rangle_0=9/14\).

For an original site with exponents \(b_i\) and total \(b\),
\[
 \Delta w/w=b^2-b-4\sum_{i<j} b_i b_j X_{ij}.
\]
The two moving sites have exponent triples \((3/2,1,1)\) and \((1/2,2,1)\). Inserting the three center averages yields
\[
 \left\langle \Delta w_y/w_y+\Delta w_u/w_u\right\rangle_0
 =-\frac{265}{98}.
\]
The site contribution is therefore \(-583\pi^2/2352\), with no new independent center integral.

## Result

With the established lower-order coefficients retained, the next actual canonical physical tube coefficient is
\[
 \boxed{\frac{5\pi^2}{48}+\frac{11\pi^2}{90}
                 -\frac{583\pi^2}{2352}
       =-\frac{379\pi^2}{17640}}
\]
at order \(128\sqrt\pi I_0\,\delta^7\log(1/\delta)\).
The geometric contributions are individually positive but are overcompensated by the site second variation. This is an exact local tube coefficient, not a change in the overall mixed-period enclosure.

