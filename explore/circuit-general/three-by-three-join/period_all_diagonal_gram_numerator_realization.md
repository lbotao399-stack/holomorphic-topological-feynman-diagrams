# One q2 position graph realizes every even diagonal master of degree at least four

Let \(m\ge4\) be even and \(P(X,Y)\) be any real polynomial. In four-dimensional Euclidean position space (\(q=2\)), take a bare \(K_{3,m}\) graph: hubs \(0,1,z\); \(m\) independent leaves; one unit position power on each of the three edges incident to each leaf. Write the squared hub separations \(A=|z|^2\), \(B=|z-1|^2\), \(C=|0-1|^2\) (take unit \(C\) after fixing scale), and
\[
 \Delta=(A+B-C)^2-4AB.
\]
The graph has the explicit polynomial Gram numerator \(\Delta^{(m-4)/2}\) and log insertion \(P(\log(A/C),\log(B/C))\). The numerator is of degree \(m-4\) in squared separations, so the net power \(3m-(m-4)=2(m+2)\) is exactly the projective power for its \(m+3\) vertices in dimension \(2q=4\).

Fix the line of the two anchors and write the moving hub as its axial coordinate plus a transverse radius \(r\); in the two-dimensional reduced plane \(z=x+iy\), \(y=\pm r\). At unit anchor separation, \(\Delta=-4r^2=(z-\bar z)^2\), since \(\Delta\) is minus four times the two-vector Gram determinant. Each independently convergent normalized leaf is the \(q=2\) triangle \(F/(z-\bar z)\). The radial angular reduction of the last hub is
\[
\frac{d^4z}{\pi^2}\ \longmapsto\ \frac{2r^2}{\pi}\,dx\,dy
=-\frac12(z-\bar z)^2\frac{d^2z}{\pi},
\]
where the two half-planes account for the factor two. Thus the weighted graph is exactly
\[
-\frac12\int_{\mathbb C}\frac{F(z,\bar z)^mP(X,Y)}{(z-\bar z)^2}\,\frac{d^2z}{\pi}
=B(m,P),
\quad X=\log A,\ Y=\log B.
\]
There is no missing symmetry factor or analytically continued Gamma factor: this is the defined normalized position scalar with its explicit numerator and log insertion.

Absolute convergence follows from the same real-plane estimates used in the diagonal ordinary theorem. Away from the three punctures, \(F=O(z-\bar z)\); close to either finite puncture, \(F/(z-\bar z)=O(1+|\log r|)\) at radial distance \(r\), and inversion reduces infinity to the first puncture. Hence the plane integral with the absolute polynomial is integrable. Before integrating the leaves, apply Tonelli to the absolute graph integrand with \(|\Delta|^{(m-4)/2}|P|\), since those factors depend only on the hubs and the leaves are integrated against positive measures. In fact expansion of the Gram numerator into monomials \(A^a B^b C^c\) gives individually convergent **signed-index/numerator** position integrals: near the finite punctures these monomials themselves are bounded and the leaf \(F/(z-\bar z)\) grows only logarithmically; at infinity \(F/(z-\bar z)=O(r^{-2}(1+|\log r|))\) and \(a+b\le m-4\), so the four-dimensional radial bound is \(r^{-5}\) times powers of logarithms. This does not turn them into graphs with only positive propagator powers.

Alternatively replace the logs by derivatives of convergent analytic hub powers \(A^{-\alpha}B^{-\beta}C^{\alpha+\beta}\), with the same Gamma-free position normalization. The puncture bounds survive a neighborhood of zero in \(\alpha,\beta\); use domination to justify any specified finite derivative. This is a uniform graph construction, not merely a list of examples.

In particular \(B(4,X^8Y)\), which supplies the sixth nonsingle W17 primitive direction absent from all fixed-letter simple poles, needs no Gram numerator and only the \(8+1\) explicit log insertions from the m=4 specialization. \(B(8,I_2)\) has Gram numerator \(\Delta^2\) and two logarithmic insertions; \(B(10,1)\) has the polynomial Gram numerator \(\Delta^3\) and no logarithms. These are actual numerator-decorated or log-decorated position graphs. A realization by undeformed ordinary graphs with only positive integer propagator powers is a separate stronger claim.