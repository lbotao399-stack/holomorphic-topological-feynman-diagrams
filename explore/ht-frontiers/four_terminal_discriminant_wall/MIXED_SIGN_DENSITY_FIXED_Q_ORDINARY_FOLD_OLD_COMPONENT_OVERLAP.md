# Literal overlap of the fixed-q fold with the older minimum component

The exact ordinary fold in the fixed-q rectangle is the already joined older minimum component, not evidence of a new component.

In the fixed-q certified rectangle use b=1/z, t=q/(1+z−q), ξ=−s, q=162/215. The exact coordinate enclosure is
- b in [50000/39857,100000/79713], strictly inside [1.249,1.273];
- t in [1620000/2243851,3240000/4487659], strictly inside [.700,.724];
- ξ in [−6.38,−6.32], strictly inside [−6.77,−5.86].

Each containment is an integer cross-multiplication, and t is decreasing in z. The public replay `explore/mixed-four-terminal/older_minimum_local_taylor_0796_replay.py` uses exactly the enclosing literal chart, not just its center. On that chart the positive weighted source has positive ξ-curvature, opposite phase-derivative edge signs, strict z monotonicity and opposite signs of the minimum on the two ratio faces. Therefore for each t the chart has exactly one actual finite negative double root, and the connected earlier construction identifies this chart with the older component. Multiplying a source by a positive smooth phase/pin factor preserves H=H_s=0 and the double-root locus, so no normalization conversion is needed for the overlap. The literal fixed-q fold must be the already identified double root at its own t.

This links the lower-ratio mixed-sign example to the existing component but proves no exclusion of other fold components elsewhere and no global phase count on the entire fixed-q line.
