# Exact reciprocal symmetry and derivative of the anisotropic collision coefficient

Let \(A,B\) range independently over the Euclidean unit disk \(\mathbb D\), and extend the normalized finite tube coefficient to every \(\rho>0\) by
\[
 C(\rho)=\int_{\mathbb D^2}
 \left[E_\rho F(2w_\rho/E_\rho)
       -\frac{T_\rho}{2}\log E_\rho\right]dA\,dB,\quad
 T_\rho=|A|+\rho|B|,\quad
 w_\rho=|A-\rho B|,\quad E_\rho=T_\rho+w_\rho.
\]
The true angular finite function \(F\) is the elementary collision function previously derived, in particular Lipschitz on \([0,1]\). The integral is over the actual two-disk relative shape; \(\rho\) measures the radii ratio after factoring the area and homogeneous small-radius power.

### Reciprocal symmetry and an exact derivative at equality

Write \(G(T,w)=(T+w)F(2w/(T+w))-(T/2)\log(T+w)\). It obeys
\[
 G(kT,kw)=kG(T,w)-\tfrac12 kT\log k .
\]
Swapping \(A,B\) and multiplying both lengths by \(\rho\) converts the pair of lengths at \(1/\rho\) into those at \(\rho\). Since \(\int_{\mathbb D^2}T_\rho=(2\pi^2/3)(1+\rho)\), the exact identity is
\[
 C(\rho)=\rho C(1/\rho)-\frac{\pi^2}{3}(1+\rho)\log\rho.
\]
In particular the symmetry-normalized function
\(C(\rho)/(1+\rho)+(\pi^2/6)\log\rho\) is even under \(\rho\mapsto1/\rho\).
The derivative exists at \(\rho=1\), and indeed at every \(\rho>0\): away from \(A=\rho B\) differentiate the two lengths; their derivatives are bounded by \(|B|\), while \(E_\rho|\partial_\rho(2w_\rho/E_\rho)|\) is bounded by \(4|B|\). On any compact range of positive \(\rho\), the only possible logarithmic singularity in the derivative is bounded by a constant times \(1+|\log|A||\) because \(E_\rho\ge|A|\). The resulting \(C|B|(1+|\log|A||)\) bound is integrable; the exceptional coincidence set has measure zero and the difference quotients obey the same envelope using absolute continuity along \(\rho\). Therefore
\[
 \boxed{ C'(1)=\tfrac12 C(1)-\frac{\pi^2}{3}. }
\]
Together with the independently proved \(C(1)<0\), this is a strict decreasing feature at equal radii. Equivalently the reciprocal-even normalized coefficient is stationary at the equal-radius point.

### Uniform negative sign for the unnormalized coefficient

In fact for every \(\rho\ge0\),
\[
 C(\rho)\le \frac{2\pi^2}{3}
 \left[\left(\tfrac12\log2-\tfrac7{12}\right)
       +\rho\left(\tfrac12\log2-\tfrac12\right)\right]<0 .
\]
To prove it, use \(F(\lambda)\le F(1)=\log2-3/4<0\) and \(E_\rho\ge T_\rho\), giving \(E_\rho F\le(\log2-3/4)T_\rho\). The ordinary triangle inequality also gives \(E_\rho=|A|+\rho|B|+|A-\rho B|\ge2|A|\). On the full two-disk shape this implies
\[
 \int T_\rho \log E_\rho
 \ge \frac{2\pi^2}{3}\left[(1+\rho)\log2-\frac13-\frac\rho2\right].
\]
Here the first-radius weighted mean of \(\log|A|\) is \(-1/3\) when the density is multiplied by \(|A|\) and \(-1/2\) otherwise, by the elementary radial integrals. Inserting the last inequality into \(C\) gives the displayed bound. The endpoint \(\rho=0\) uses the continuous extension already justified, and illustrates that this sign holds even in arbitrarily anisotropic families.

Neither identity asserts monotonicity on all radius ratios, and neither alters the global mixed-period enclosure.

