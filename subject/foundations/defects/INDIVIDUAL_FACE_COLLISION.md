# Sharp shrinking-collar limit on one normal lower Schwinger face

Use a two-edge oriented path on the half-line, fixed endpoint heights A,B>0, one integrated normal vertex, uniform Neumann (+1) or Dirichlet (−1) image sign η, and zero projected normal momentum. This section concerns the **individual** inward face t₁=ε with t₂ ranging from ε to finite L. Let d=A−B and D=A+B. In the repo orientation of HALFSPACE_NORMAL_CONTACT_UV.md, the individual contribution is exactly
\[
F_{\eta}^{\varepsilon,L}(A,B)=f_{\varepsilon,L}(d)+\eta f_{\varepsilon,L}(D),\qquad
f_{\varepsilon,L}(x)=\sqrt{\pi}\left[\operatorname{erf}\!\left(\frac{x}{\sqrt{2\varepsilon}}\right)-\operatorname{erf}\!\left(\frac{x}{\sqrt{L+\varepsilon}}\right)\right].
\]
Indeed, the two image displacements after folding are d and D; in a displacement channel x the normal row pulled back to this face is \(x e^{-x^{2}/(\varepsilon+t_2)}dt_2/(\varepsilon+t_2)^{3/2}\). The Gaussian primitive gives the formula also at x=0, without dividing by x.

At any fixed D>0, after subtracting the common reflected limit \(\eta\sqrt\pi\operatorname{erfc}(D/\sqrt L)\), the direct term gives zero at d=0, but its limit is +√π as d→0⁺ after ε↓0 and −√π on the opposite side. More sharply, along \(d=c\sqrt{\varepsilon}\) with real fixed c the limit is exactly \(\sqrt\pi\operatorname{erf}(c/\sqrt2)\). Thus this individual-face limit is not uniform through endpoint collisions, even at finite upper cutoff and with the reflected channel retained. The noncommutation here is between **endpoint displacement and the lower cutoff**, not between the two Schwinger cutoffs.

There is an explicit error estimate valid on that collar:
\[
\left|F_\eta^{\varepsilon,L}
  -\sqrt\pi\operatorname{erf}(c/\sqrt2)
  -\eta\sqrt\pi\operatorname{erfc}(D/\sqrt L)\right|
\le \frac{2|c|\sqrt\varepsilon}{\sqrt L}+\frac{D\varepsilon}{L^{3/2}}
+\sqrt\pi\operatorname{erfc}(D/\sqrt{2\varepsilon}).
\]
Use the derivative bound for erf and the mean-value bound on \((L+\varepsilon)^{-1/2}-L^{-1/2}\). At zero normal momentum the other inward lower face is exactly the negative of this face, by exchanging t₁ and t₂. Thus the full inward chain is identically zero here. In particular, this counterexample neither asserts a collision pathology for the full chain nor constructs a renormalized distribution.

Run `python -B subject/foundations/defects/check_individual_face_collision.py`. The replay directly integrates the a,b=±1 signed Gaussian channels (including their exterior-image parity) and checks the exact value and collar bound.
