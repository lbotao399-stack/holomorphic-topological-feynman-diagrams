# A finite weight-ten level-two hyperlogarithm bound for the first logged six-star moment

This note supplies a dimensional reduction and a filtered evaluation algorithm for \(\mathcal B_{1,1,0}\). It does not claim an explicit reduced ordinary-MZV vector. The [previous qualitative ordinary-MZV membership result](STAR_QUALITATIVE_MZV_MEMBERSHIP.md) uses Schnetz independently. The present argument proves that, in addition, the result lies in the space of level-two regularized iterated integrals of weights at most ten, and gives a bounded construction in that alphabet.

## An exact two-variable formula

Start with the positive five-cube formula in the [positive-cone note](LOGGED_STAR_POSITIVE_CONE.md). For each \((p_1,p_2,p_3,p_4)\in\{0,1\}^4\) put \(j=4-\sum p_i\). For \(A=t x_1\), \(B=t x_4\), the integrations over \(x_2,x_3\) yield the product of divided differences
\[
 \frac{\operatorname{Li}_{p_2+1}(A)-\operatorname{Li}_{p_2+1}(B)}{A-B}
 \frac{\operatorname{Li}_{p_3+1}(A)-\operatorname{Li}_{p_3+1}(B)}{A-B}.
\]
This follows from partial fractions and
\(\int_0^1 (-\log x)^p(1-a x)^{-1}dx=p!\operatorname{Li}_{p+1}(a)/a\), with \(p=0,1\). The Jacobian for \(x_1,x_4\) gives \(dx_1dx_4=dA\,dB/t^2\). The remaining rational \(t\)-factor times this Jacobian is \(-1/t+2/(t-AB)\). Exchange \(A,B\) in the full subset sum, take twice the triangle \(0<B<A<1\), and let \(T_A=-\log A,T_B=-\log B\). Define
\[
 K_n(A,B)=\frac{T_A^{n+1}}{n+1}
  +2\sum_{v=0}^n (-1)^v \frac{n!}{(n-v)!}T_A^{n-v}\operatorname{Li}_{v+1}(B)
  -2(-1)^n n!\operatorname{Li}_{n+1}(AB).
\]
This is the exact integral of \((-\log t)^n(-1/t+2/(t-AB))\) over \(A<t<1\), by geometric expansion in \(AB/t\) and integrating each exponential against a logarithmic power. Since \(-\log x_1=T_A+\log t\), \(-\log x_4=T_B+\log t\), the moment is
\[
 \mathcal B_{1,1,0}
 = 2\sum_{p\in\{0,1\}^4}\frac{384}{2^{j+3}}
 \int_{0<B<A<1}\frac{H_p(A,B)}{(A-B)^2}\,dA\,dB ,
\]
where
\[
 H_p(A,B)=
 \prod_{i=2,3}\big(\operatorname{Li}_{p_i+1}(A)-\operatorname{Li}_{p_i+1}(B)\big)
 \sum_{a=0}^{p_1}\sum_{b=0}^{p_4}(-1)^{a+b}
  T_A^{p_1-a}T_B^{p_4-b}K_{j+2+a+b}(A,B).
\]
Each numerator has formal ordinary input weight nine: the differences contribute \(p_2+p_3+2\), the outside logarithms \(p_1+p_4-a-b\), and \(K\) has weight \(j+3+a+b\). A direct numerical control using this triangle formula (without relying on the prior angular quadrature) gives 185.7383973, 185.2841653, 185.1663865, and 185.1457667 at 24, 48, 96, and 192 Gauss nodes, approaching the independent value \(185.1427106500\ldots\). This is a convergence control, not a proof of numeric accuracy.

## Weight-ten bound and explicit finite word procedure

For fixed \(0<A<1\) integrate by parts in \(B\) using \(\partial_B(A-B)^{-1}=(A-B)^{-2}\). The upper endpoint term is zero because of the two divided differences. At \(B=0\), use the regularized finite coefficient of \(H_p(A,B)/(A-B)\): for any \(\varepsilon>0\) the equality holds on \(\varepsilon<B<A\); taking finite parts preserves it, and the original integral on the left converges. The boundary term is minus the finite coefficient of \(H_p(A,B)/A\); \(H_p\) has no negative powers of \(B\). It has weight nine before outer integration.

The remaining term is minus the integral of \((\partial_B H_p)/(A-B)\). By the ordinary derivative of \(\operatorname{Li}_k\) and \(\log B\), \(\partial_BH_p\) has weight-eight coefficients with simple poles at \(B=0,1,1/A\). For generic \(A\) these are all distinct from \(B=A\); elementary partial fractions leave a \(B\)-alphabet \(\{0,1,1/A,A\}\). Under \(B=A v\) the sphere letters are \(\{0,1,1/A,1/A^2,\infty\}\), endpoints 0 and 1. Logarithms of \(A\) augment the coefficients at the same total weight. Shuffle the \(v\)-hyperlogs in each term; append/prepend the simple-pole letter according to the ordinary hyperlog convention; evaluate at the two tangential endpoints \(v=0,1\). This yields weight at most nine counting the ordinary constants and all notation-dependent word factors, including the \(B=0\) boundary.

For the remaining one-parameter functions use [Goncharov’s total-differential formula](https://arxiv.org/abs/math/0103059), Theorem 2.1, for iterated integrals with moving letters: their differential is a sum over deleting one letter and taking the \(d\log\) of ratios of neighboring differences, with repeated-letter cases obtained by tangential regularization. Difference, endpoint and scaling factors here are rational functions in \(A\) with zeros or poles only at \(0,\pm1,\infty\). Hence all remaining iterated integrations in \(A\) use \(\{0,\pm1\}\). To initialize at \(A=0\), every regularized \(v\)-word containing a moving letter \(1/A\) or \(1/A^2\) tends to zero: the corresponding one-form is \(O(A)\) on \([0,1]\), while regularized endpoint divisions with fixed letters produce integrable logarithmic powers (equivalently shuffle-remove leading and trailing fixed endpoint logarithms before this bound). The words containing fixed letters alone initialize at ordinary regularized MZVs. This proves by word-length induction that the parameterized endpoint functions can be represented through the level-two alphabet with a filtered bound, without introducing unspecified integration constants. Rational coefficients carried from the \(B\)-partial fractions also have poles only at \(0,\pm1,\infty\). Higher rational poles in \(A\), if present in an intermediate decomposition, are removed by ordinary integration by parts without adding a letter. Thus the last \(A\) integration adds at most one to the weight; the B-boundary contribution obeys the same bound.

Finally the sum of the regularized outer finite parts equals the original ordered-triangle integral: all identities are applied first with fixed \(A\) and the last \(A\)-cutoff is sent independently to both endpoints of the already-convergent total. This proves the level-two weight-ten claim. It is **not** an assignment of numerical independence, nor does combining it with qualitative ordinary MZV membership automatically give a certified ordinary-MZV basis or an ordinary motivic weight-ten representation.

An independent numerical sanity check of the closed scale kernel \(K_n\) used 84 finite-interval quadratures, at orders zero through six and 12 points in the open triangle; the maximum absolute discrepancy was below \(4\times10^{-13}\). This check tests the closed scale kernel, not the hyperlogarithmic conclusion, which follows from the alphabet and endpoint argument above.


## Explicit rational word certificate

The [standard-library replay](period_six_star_logged_euler_word_replay.py) computes all coefficients as rational numbers. Under \(B=Av\), the first letter of a \(v\)-word in \(H_p\) is either \(0\) or \(1/A\); the \(1/A^2\) occurrences come from \(\operatorname{Li}_{n+1}(AB)\) with \(n\ge2\), so they cannot lead a shuffle. Partial fractions after differentiating the first letter therefore give only the simple remaining \(A\)-prefactors \(1/A\) and \(1/(A-1)\). The explicit recursion gives a total-weight-ten formal expression, with **751 nonzero product coefficients** in tangential endpoint words. The script checks the JSON coefficient digest and accepts a `--json` argument to emit the entire vector. Independently evaluating the endpoint words by midpoint path composition gives \(185.14271065029152\); this is a numerical control, not a fit or a certified rounding of the exact moment.

After shuffle-flattening, the 751 surviving endpoint words include 280 with one letter \(-1\), 124 with two, and 347 with none. Thus shuffle alone has not removed the alternating alphabet. As an exact first test, the coefficient of \(\log 2\) in the length-one infinitesimal coaction cut cancels word by word. The rational cut counts the difference of the two adjacent distances equal to two, assigning zero to the regularized coincident logarithm with the unit tangent. This is **one necessary unramification check**, not a full descent or an ordinary MZV coefficient vector.
