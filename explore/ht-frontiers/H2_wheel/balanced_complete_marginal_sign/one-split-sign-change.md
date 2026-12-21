# Genuine sign change after one complete split integration
Fix the balanced terminal response \((a,b,1)=(1,1,1)\) of the projected physical Q/8 wheel, with the fixed exterior phase stripped. After both opposite-spoke integrations, integrate the **entire** second split \(y\in[0,1]\), retaining \(x=2^{-22}\) and third split \(z\). This truly integrated density changes sign between these two interior choices:
\[
 \begin{array}{c|c}
 z& F_{\rm integrate\,y}(x,z)\\ \hline
 59/64 & \displaystyle \ge 56377229307531485956945/19342813113834066795298816 > 0.0029\\
 1/2 & \displaystyle \le -747402503459919452340221/9671406556917033397649408 < -0.077
 \end{array}
\]
The fixed positive units are the same reduced balanced units as the established all-x marginal. The replay proves both directed inequalities by exact rational arithmetic, and exits 0. Continuity for nearby positive terminal shapes and interior retained splits follows directly from the strictly positive compact-interval denominator, so each sign is stable on a nonempty open patch. In particular the sign change is not a pointwise statement before any split integration, and not a floating-point large-covariance artifact.

**Proof details.** The exact physical quotient Q is reconstructed and the two balanced angular primitive coefficients are ordered with a rational \(\pi,1/\sqrt3\) enclosure. The held splits \(x,z\) then evaluate their exact Bernstein basis factors. For the positive result bound the negative of the signed polynomial from above; for the negative result bound the polynomial from above. At fixed \(x,z\) the common denominator \(D(y)=S(x,y,z)S(1-x,1-y,1-z)\) is separately concave as a y quadratic and strictly positive on [0,1]. For positive upper coefficients, \(D^{-13/2}\) is convex, bounded above by the interval secant, and its integration against each normalized Beta row uses the exact Beta mean. For negative coefficients, first use \(E[D]\le D(Ey)\) by concavity, then pooled Jensen to bound the inverse-power mean below. This makes the signed interval upper valid. Dyadic subdivision tracks exact volume and every upper is rounded outward independently; the positive witness required 25 refinements and the negative witness no refinements.

This sign change shows why the all-x theorem **cannot** be promoted to arbitrary nonnegative selectors in both retained coordinates \(x,z\) at once, even though it does control arbitrary single retained-x filtering after y and z have both been integrated. It also does not yield a positive **whole three-split fibre** anywhere; because the remaining z integral is negative at this x, the open positive patch is outweighed by negative regions. Numerically apparent positives for entire fibres at very disparate outer rates are not implied; in particular extreme floating scouts may fail when the physical source polynomial is accumulated exactly.

Replay: one-split-sign-change-replay.py.

## Explicit positive open terminal/split neighborhood, not merely continuity
Let \(\delta=1/4{,}000{,}000,\ X=2^{-22}, Z=59/64\). The y-integrated positive response is >\(3/2000\) in the same reduced units throughout
\[
 |a-1|,|b-1|\le\delta,\qquad |x-X|\le \delta X,\qquad |z-Z|\le\delta(1-Z).
\]
Replace the exact Q coefficients by their absolute values, not the final summed polynomial's absolute value, and redo the angular evaluation and full y integration in the positive witness chart. The independent directed abs bound in the center is \(95390513657544865725536993/2417851639229258349412352<40\), exit 0. For \(R=(1-\delta)^{-1}\), the previously established raw positive monomial shape comparison costs \(R^{79}\) in the reduced normalization. Changing \(x,z\) with \(y\) fixed changes each positive retained coordinate and its complement by ratios in \([R^{-1},R]\). The ordinary split monomial powers cost at most \(R^{32}\) and the two first/companion \(S\) powers at most \(R^{26}\), for a combined cost of \(R^{137}\). Thus the total signed variation is at most \(40(R^{137}-1)<7/5000\), whose subtraction from the earlier exact positive lower still exceeds \(3/2000\). All displayed latter inequalities are checked exactly by the same independent replay. This yields a rigorously positive test-profile mass for any integrable nonnegative shape/retained-\((x,z)\) filter supported inside the box and of nonzero mass, with \(y\) completely integrated. It is not a positive unfiltered complete split fibre. Replay: one-split-positive-neighborhood-replay.py.
