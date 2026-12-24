# Uniform two-large wheel crossover: all three exact fronts, with a half-power error
For the fixed projected physical Q/8 wheel, as \(\min(a,b)\to\infty\) with **no ratio restriction**,
\[
\begin{split}
 F(a,b)=&-\frac{512\pi}{496125}(ab)^{5/2}
 -\frac{294912\pi}{12733875}\big(\sqrt a\,b^3+a^3\sqrt b\big)\\
 &+O\!\left(\min(a,b)^{-1/2}
   \big[(ab)^{5/2}+\sqrt a\,b^3+a^3\sqrt b\big]\right).
\end{split}
\]
Thus the simultaneous double layer and the two anisotropic bulk fronts are all strictly negative. Relative to the \((ab)^{5/2}\) layer, competition occurs at order \(b=a^4\) or \(a=b^4\), not at order \(a=b\). This supplies exact leading information for every escape of the both-large corner, not only bounded ratio rays. It does not imply a practical onset radius or whole finite outer-period sign.

## Exact partition and the three Pareto exponents
For all 16,810 source rows and their four split x,y quadrants, the previous exact unsigned power vectors have exactly three Pareto-maximal pairs:
\[
(1/2,3),\quad(5/2,5/2),\quad(3,1/2).
\]
The eventual b³-bulk and a³-bulk families each have 816 source rows. They are disjoint from each other and from the 162 same-star double-layer rows. Every row attaining the nominal \((1/2,3)\) Pareto vector is in the b³-bulk family, likewise for its reflection. All 162 central-family rows attain \((5/2,5/2)\) in exactly one same-star layer quadrant and no other Pareto pair elsewhere. Every one of these 1794 rows is negative. A row/quadrant not in the indicated leading contribution has a vector dominated by one of the three pairs with at least half an integer gap in one coordinate; hence every residual is bounded by the displayed \(\min(a,b)^{-1/2}\) factor times the three positive front sizes. The quantitative sign-independent absolute geometry bounds are exactly the existing quadrant test, now with all exponent vectors checked.

## Actual coefficients and uniform rate on each front
For the b³-bulk family, the previously established serial y-half followed by x-half estimate gives a exponent at most \(1/2\) for its two y moments. Taking their b→∞ limits suppresses the y shift dependence by \(O(b^{-1/2})\) with the same a factor. Thus this family equals \(b^3 L(a)+O(a^{1/2}b^{5/2})\) uniformly over \(a,b\ge1\), not only for compact a. The exact all-shape result gives \(L(a)=-(294912\pi/12733875)\sqrt a+O(1)\). Reflect to get the a³ family. Disjoint source supports are crucial here.

On a central same-star layer retain the exact substitutions \(x=zU/a,y=zV/b\). After its leading shape powers are extracted, the bound \(U^{i}V^{j}(U+V+UV)^{-13/2}\) is integrable in \(U,V\), with each large marginal bounded by a constant times \(U^{-3/2}\) or \(V^{-3/2}\). The scaled true quadrant has upper cutoffs \(a/(2z),b/(2z)\); removing them costs \(O(a^{-1/2}+b^{-1/2})\). On the retained quadrant the companion inverse factor and ordinary monomials are controlled relative to their leading normal forms by \(O(1/a+1/b+x+y)\) because \(1-x,1-y\ge1/2\) and normalized companion quadratic ≥1/4. The resulting integrated error is bounded by \(O(a^{-1/2}+b^{-1/2})\) by integrating \(\min(1,U/a)\) and its reflected partner against the same marginal bounds. The angular prefactors have \(O(1/a+1/b)\) relative error. No comparable-rate hypothesis is needed for these bounds. The same exact two Beta and z moments of the earlier comparable-ray theorem thus supply coefficient \(-512\pi/496125\) with the new uniform rate.

## Integrated strong-corner overlap
One direct application is
\[
\int_{a,b\ge B}H(a,b)\,da\,db
=-\frac{256\pi}{4465125}B^{-3}+o(B^{-3}).
\]
Indeed use \(a=B\alpha,b=B\beta\) with \(\alpha,\beta\ge1\); all exact quadrant exponents have total ≤5 and each component ≤3, giving an integrable dominating finite sum of \(\alpha^{x-5}\beta^{y-5}\). The physical limiting density \(B^5H(B\alpha,B\beta)\) is \(-64\pi(\alpha\beta)^{-5/2}/496125\) from the central front. Integrating each shape factor gives \(2/3\). In particular the overlap of the two whole strong outer tails is smaller than its previous \(O(B^{-2})\) bound and must only enter at order \(B^{-3}\). The signed interior total is still unknown.
