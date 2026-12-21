# Quantitative degeneration of the negative-imaginary exceptional edge

Fix a=i and T=−iε, with ε>0. Put s0=(1+ε)^−1, y0=εs0, X=x+z, t=(z−x)/X, v=(y−y0)/X. The actual exact identities, including the normalization correction verified by direct polynomial expansion, are

U/X=−ε(t+i)/2+X Q,  V/X=t/2+i((1+ε)v−1/2)+X Q,

Q=−(1+ε)(t+i)v/2+i(1−t²)/4.

The actual dark linear star here is (1+ε) times the earlier misnormalized dark linear expression. In particular its anchor t=1,v=0 is (1−i)/2 independently of ε.

## Normal pole positions, slopes, and the collapsing window

For 0<X≪1 the dark zero is exactly t=0,v=s0/2. At that point the real slope in t is (1/2−X/4), and the imaginary slope in v is (1+ε)(1−X/2); their product is (1+ε)(1−X/2)^2/2, with other real-normal off-diagonal derivatives zero. This determinant stays bounded below uniformly for ε near zero and X in a fixed bounded small interval. The *other* star there is exactly U/X=−iε/2. Its magnitude and distance from the principal cut therefore both vanish linearly in ε. At X=0, throughout |t|≤1, U1=−ε(t+i)/2 likewise has imaginary part −ε/2 and magnitude comparable to ε.

The bright zero, when present in the physical angular strip, is exactly t=0,v=s0/2−εs0/X. Its angular normal determinant is (1+ε)X²/8, with real and imaginary slopes −X/4 and −(1+ε)X/2 respectively. The other normalized star there is −iε(1/X−1/2). Thus the dark-bright angular separation is εs0/X. The physical lower y boundary lies at v=−εs0/X, exactly s0/2 below the bright zero. In particular y0 itself shrinks linearly in ε, and at X of order ε neither that boundary nor the bright pole necessarily stays outside a chart of fixed v width.

The single-dark chart lower bound by the unperturbed bright star requires X(1+|v|)≲ε with a small constant, as the exact remainder XQ is bounded by O(X(1+|v|)). On that range U/X is uniformly comparable to ε and off cut. At fixed bounded v, differentiating its ordinary principal inverse p=11/2 away from cuts can cost ε^−11/2−j at derivative order j; with growing v the elementary bound includes (1+|v|)^j. These power losses and the necessary physical Y window of size O(ε) are the specific reasons the fixed-detuning estimates cannot be passed uniformly to ε→0. They do not arise from a degenerating dark angular change of coordinates.

## Actual logarithmic anchor vanishes, but only after its exact weighted scaling

At the regular anchor (t,v)=(1,0), the exact corrected polynomial extraction gives N8=P+QΦ with P,Q as in the all-positive-detuning note. Since Φ(−iε)=1+O(ε), the constant coefficients of P5 and Q1 give N8=ε^10(−5539−2085i)/90090+O(ε^11). The normalized star arguments at this anchor are −3π/4 and −π/4. Their principal powers therefore multiply with phase exp(11iπ/2)=−i, not with a principal power of their product. Including the Jacobian half, the logarithmic pointwise coefficient is

G2(1,0)=2^(9/2)(−2085+5539i) ε^(9/2)/90090+O(ε^(11/2)).

This is a statement about a regular logarithmic anchor, not the integral of G2 over all angular directions or any net scheme dependence after summing other edges. The exact logarithmic coefficient is nonzero at each fixed ε, but its anchor size goes to zero. Conversely the geometric companion gap and separation deteriorate. At the unresolved double scale X=εR with R of order one, both angular pole positions remain at finite v and the y boundary can enter the same chart. A new double-scale source analysis would be needed to determine the negative-angle complete detuning limit. No such limit is claimed here.

Replay: `python check_near_zero_edge_geometry.py` checks exact polynomial identities, both angular poles and determinants, and the anchor coefficient using the constants already verified by the independent compact source extraction.