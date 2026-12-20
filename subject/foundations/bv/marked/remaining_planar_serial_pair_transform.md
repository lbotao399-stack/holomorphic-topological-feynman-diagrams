# Six-retained-variable dual pair transform for 24 unresolved serial-ear probes

This is an exact reduction of scalar monomials, not a final exact value for any further selected six-loop coefficient. It is independent of the five tight-cut values already closed. Of the remaining 34 serial-ear probes with algebraic four-loop insertions, the original graphs for target entries 0,1,2,6,8 (24 probes) are planar. Entries 3,10,11,12,14 (10 probes) are nonplanar, so this particular transform does not cover them. The classification uses exhaustive rotation systems at these finite labeled graphs; the [chart table](planar_serial_pair_charts.json) and [enumeration replay](planar_serial_pair_charts.py) are included, with compact JSON SHA-256 79b0d1950df1b5b1b8af861341cb9d1674fd39500aa8a5a8e09c3f2ea0dbd717.

## Graph and scalar setup

Apply the exact bare six-loop Wick forest formula to the **original** planar graph (not a new exchange of the residual four-loop insertion). The proved bare Kirchhoff factor permits using determinant pole \(q=13/2\) (one can also carry a larger half-integer pole). Numerator collection gives integer Schwinger powers. Invert to the planar-dual tree determinant, merge the pair of parallel edges coming from the original degree-two ear, and record its exact factor \(B(\alpha,\beta)\); the merged edge has integer power \(\alpha+\beta\). The remaining dual position graph has 7 vertices. Every chart in the accompanying JSON has a 3-vertex interface separating two components, each an adjacent pair \((x,y)\). In each pair, \(x\) is trivalent: it sees \(y\) and two interface terminals \(A,B\); \(y\) sees \(x\), the third terminal \(C\), and one or both of \(A,B\). Hence two three-point reductions can be performed independently at \(x\), one in each pair. This is not an independent-star decomposition all the way to three terminals.

Let \(\alpha_e\) be a single convergent monomial's position powers after merging. The positive tree-side scalar period converts by Gaussian Schwinger integration and fixing one terminal distance to 1:
\[
 \int_{\rm proj}\frac{\prod s_e^{\alpha_e}}{\det L(s)^q}\prod{}' \frac{ds_e}{s_e}
 =\frac{\prod_e\Gamma(\alpha_e)}{\Gamma(q)\pi^{5q}}
     \int_{(\mathbb R^{2q})^5}\prod_e |x_i-x_j|^{-2\alpha_e}\prod{}'dx_i .
\]
The removed variables in position are the anchor and the unit terminal; the exponent five follows from 7 vertices. Derivation uses the terminal radial Gamma integral, \(|S^{2q-1}|=2\pi^q/\Gamma(q)\), and homogeneity \(\sum\alpha_e=6q\). Signless scalar powers must be checked after collection; the established absolute signed Wick sector bounds imply strict monomial convergence by the positive tree polynomial and generic nonvanishing of the collected face coefficient. Apply formulas to the convergent monomials; no period identification by analytic continuation is needed.

## Explicit transform of one pair

Strip gamma factors at the three edges incident to \(x\) using the pinned odd-dimensional star recurrence. For positive integer inputs \(\beta_i<q\), \(\sum\beta_i>q\), the \(\prod\Gamma(\beta_i)\)-normalized \(x\) star is \(\pi^{q+3/2}\) times a finite rational sum
\[
 c_\nu |A-B|^{r_\nu}|y-A|^{s_\nu}|y-B|^{t_\nu}
              (|A-B|+|y-A|+|y-B|)^{p_\nu}.
\]
The coefficient list is exactly the published repository routine (its Laplacian continuation for integer powers, when required, is a recurrence on convergent three-point kernels). Keep its finite sum grouped whenever a term alone is not integrable. Nothing in the following azimuth integration assumes termwise outer convergence.

Put the two first terminals at separation \(2a\) on the axis. Let \((\xi,\eta)\) be the prolate coordinates of \(y\), \((\chi,\nu)\) those of \(C\), with \(\xi,\chi\ge1\), \(\eta,\nu\in[-1,1]\). With a consistent focus labeling,
\[
 |y-A|=a(\xi+\eta),\quad |y-B|=a(\xi-\eta),\quad
 z_y=a\xi\eta,\quad \rho_y=a\sqrt{(\xi^2-1)(1-\eta^2)}.
\]
Thus the star perimeter is the especially simple \(2a(\xi+1)\). The remaining ordinary \(yA,yB\) edge factors, when present, only multiply the powers of \(\xi\pm\eta\). The third-terminal denominator is \((U-V\cos\phi)^c\), with \(c\) a positive integer,
\[
 U=\rho_y^2+\rho_C^2+(z_y-z_C)^2,\qquad V=2\rho_y\rho_C.
\]
The exact measure is
\[
 a^{2q}(\xi^2-\eta^2)[(\xi^2-1)(1-\eta^2)]^{q-3/2}
     d\xi\,d\eta\, |S^{2q-3}|\sin^{2q-3}\phi\,d\phi .
\]
Fix \(h=q-3/2=5\) for these graphs. Write \(J_h(U,V)=\pi^{-1}\int_0^\pi \sin^{2h}\phi/(U-V\cos\phi)\,d\phi\). Elementary division of \(1-\cos^2\phi\) gives
\[
 J_0=(U^2-V^2)^{-1/2},\quad
 J_h=\frac{\binom{2h-2}{h-1}}{4^{h-1}}\frac{U}{V^2}
          +\left(1-\frac{U^2}{V^2}\right)J_{h-1}.
\]
The azimuth integral with power \(c\) is \(\pi(-1)^{c-1}\partial_U^{c-1}J_h/(c-1)!\). Apparent \(V=0\) poles are removable and can be evaluated by the elementary beta limit. At the codimension-two equality \(U=V\) use the original grouped integral prescription; the scalar monomial remains locally integrable in the remaining variables. This reduces each pair to **two real integrations** \((\xi,\eta)\), retaining all rational and square-root factors exactly.

## Glue and scope

Choose one terminal distance globally equal to one. The remaining two side lengths \(u,v\) range over the open triangle domain \(|u-v|<1<u+v\), with radial Jacobian
\[
 |S^{2q-2}|\,uv\left[\frac{((u+v)^2-1)(1-(u-v)^2)}4\right]^{q-3/2}\,du\,dv.
\]
Multiply the two reduced pair kernels at those side lengths, and the at most two original direct terminal-edge factors from the chart. This is a six-real-variable algebraic representation (two coordinates for each pair and two side lengths). It can be placed on bounded domains by rational maps for the side/perimetric variables and each \(\xi\). The net explicit scalar normalization leaves one power of \(\pi\) times rational factors: two star factors \(\pi^{q+3/2}\), two azimuth areas \(|S^{2q-3}|\pi\), the terminal \(|S^{2q-2}|\), and \(\pi^{-5q}/\Gamma(q)\). Exact beta and vertex-order factors are in the formulas, so no independent angular volumes are to be inserted.

At fixed \(\xi,\chi,\nu\), \((U^2-V^2)/a^4\) as a function of \(\eta\) is
\[
 [\xi^2+\eta^2+\chi^2+\nu^2-2-2\xi\eta\chi\nu]^2
       -4(\xi^2-1)(1-\eta^2)(\chi^2-1)(1-\nu^2).
\]
For \((\xi,\chi,\nu)=(3/2,2,1/3)\) it is the squarefree quartic \(\eta^4-4\eta^3+(469/18)\eta^2-(157/9)\eta+7369/1296\), independently checked by a characteristic-zero gcd. Thus treating the residual square root as a universally rationalizable conic would be incorrect. There could be cancellations across terms/monomials or further whole-integral reductions: no assertion of nonmembership in any period family follows.

The [normalization replay](planar_serial_pair_checks.py) verifies the angle recurrence exactly at rational test parameters (e.g. normalized \(J_{5,1}(5/4,3/4)=384143/1889568\)), confirms the prolate volume against an independent 13D Gaussian, and checks a generic three-point block against direct Schwinger-simplex quadrature. The checks support the normalization and transform only. Not yet evaluated: the conditional two-vertex blocks at general triangle side lengths, or any complete selected coefficient with this representation.
