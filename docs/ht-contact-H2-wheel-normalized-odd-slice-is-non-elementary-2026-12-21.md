# Exact residue-divisor obstruction to an elementary primitive on the wheel slice

This advances the fixed one-parameter normalized odd wheel slice only; it is not a claim about the full five-dimensional period, zeta arithmetic, or the value of a definite integral.

Pull back the Cauchy one-pole odd differential to the explicitly parametrized pole curve of the preceding residue proof:

    t=f(w)=(20w²−22w−5)/(2(−6w²+5w+4)),
    U(f(w))=−(8w−7)^2/[2(2w+1)(3w−4)].
    E': v²=P(w)=w(w−1)(20w²−22w−5).

Because w(w−1)f(w)/(U(f(w))/(w−7/8)^2)=P(w)/64, the one-pole differential α is a rational function of w times dw/v over Q. The normalized odd differential on the original elliptic slice is its trace in the neighborhood used for the residue result, but proving non-elementarity of α alone would not imply non-elementarity of its global trace without a residue-divisor argument on the latter curve. The quadratic trace projection at the end isolates α from the pulled-back summed differential and transfers the obstruction to the physical sum.

## Residue square-class separation on E'

All poles of α project to w in {0,1,7/8,9/4,−1/2,4/3,∞}. This follows directly from its rational residue formula: denominators can only come from v², w(w−1), U(f), f, or the root derivative

    T_x(w,f(w))=−(4w−9)(8w−7)/[(2w+1)(3w−4)];

in fact f enters the analytic radical P(w)/64, not as an additional denominator. Any zeros of P itself are hyperelliptic branch points where α has zero residue, because α changes sign under v→−v and the point is invariant. At the other listed rational points, the residue lies in the Q-span of the square root of P at that point (a Laurent expansion uses only rational Taylor coefficients times that radical). The nonzero candidates at 9/4,−1/2,4/3 have square classes 935,33,11 respectively; the infinity square class is 5 from the leading coefficient 20. None is the class 1001 of the two points above w*=7/8. At those points the actual exact residue, from the earlier 205-term jet replay, is opposite and nonzero, ±r sqrt(1001)/256 with r=1257512033201539843050419/911103605480100027899904. Distinct positive square-class radicals are linearly independent over Q (use the characters of their multiquadratic field). Their coefficients need not otherwise be evaluated.

## The isolated divisor is nontorsion

Take w=0 as elliptic origin. The birational Weierstrass chart X=5/w, Y=5v/w² gives

    Y²=X³+17X²−210X+500.

The two isolated residue points P_* and −P_* have X=40/7 and Y=±10 sqrt(1001)/49. On the quadratic twist d=1001, write X_d=d X and Y_d=d^(3/2)Y, so P_* is rational with coordinates (40d/7,10d²/49). Its good reductions at primes 19 and 23 are (1,12) and (16,20) of orders 12 and 8 respectively. Both computations use the exact elliptic doubling/addition law; see the replay below. If P_* were torsion, its 3-primary part would have to be nontrivial by the mod-19 order and preserved by reduction at 23, where the order has no factor 3. Contradiction. Thus the divisor P_*−(−P_*) has infinite order (its class is 2P_*).

## Application of Liouville's elementary integration criterion

If an algebraic differential has an elementary primitive, its differential is exact plus a finite sum c_j dlog g_j with c_j constants and g_j algebraic; field trace/norm permits all g_j to be on the original curve. Then applying any Q-linear functional on the constants to its residue divisor gives a rational linear combination of principal divisors, because each dlog residue is an integer order of vanishing. Choose the functional to vanish on sqrt(935),sqrt(33),sqrt(11),sqrt(5) and pick out sqrt(1001). It exists by the square-class separation and extends to the Q-vector space also containing the finitely many c_j. The resulting nonzero multiple of P_*−(−P_*) would be torsion, contradicting the reduction proof.

## Why this also obstructs the summed physical odd slice

Let w' be the other root, a rational function of w because t=f(w). Pass to the quadratic extension of the pole curve E' by sqrt(E(f(w))), where E(t)=(8t+5)(6t+7). This extension is genuinely quadratic:

    E(f(w)) = w(w−1)(18w−13)(50w−63)/[(2w+1)^2(3w−4)^2].

It has simple zeros at w=13/18 and 63/50, neither a branch point of E', and thus is not a square on E'. The pulled-back normalized summed odd differential is α+β, where α is the single pole at w and β is the single pole at w', with the selected sign included. All coefficients and changes of variables are rational in w except the respective radicals sqrt(t/U)*sqrt(w(w−1)) and sqrt(t/U)*sqrt(w'(w'−1)). Their product is a nonzero rational function of w times sqrt(E(f(w))); this uses the product of the two endpoint factors via T(0,t)T(1,t). The first radical is meromorphic on E' itself, so β is anti-invariant under the quadratic extension involution, whereas α is invariant. The trace of the pulled-back summed differential to E' is exactly 2α. If the summed normalized odd differential were elementary, pullback and trace would preserve elementary primitives by the same exact/logarithmic trace-and-norm argument. That would force α elementary, contradiction. Thus **the actual normalized odd wheel slice does not admit an elementary primitive**, not merely a single labeled contribution.

Exact arithmetic replay: ht-contact-H2-wheel-non-elementary-slice-torsion-replay-2026-12-21.py, with the actual rational residue computed independently in ht-contact-H2-wheel-normalized-odd-component-residue-replay-2026-12-21.py. No transcendence or nonvanishing of any definite integral follows. The obstruction is a non-torsion third-kind residue divisor, so subtracting logarithmic differentials cannot exhaust it; no separate first-kind remainder is required.
The remaining normalized rational-part differential is elementary: after dropping the same constants it is R_rational(t)*sqrt(t/U) dt, and the conic g²=t/(11t+13) is rationalized by t=13g²/(1−11g²). Thus adding this term cannot make the odd part elementary; the **full fixed one-parameter normalized wheel density** also has no elementary primitive.