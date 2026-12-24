# Exact reflection of the two physical split-cube endpoint caps

For the actual signed source rows at fixed outer rates, the involution exchanging split variables with their complements swaps the outgoing exponent triple with the incoming triple and the two star powers. The two angular labels stay **unchanged**. Every one of the 15,842 signed coefficients is invariant under precisely this involution; swapping angular labels would not be correct.

Under the affine change (x,y,z)→(1−x,1−y,1−z), the two stars exchange. Their exact principal powers and the signed source numerator therefore reproduce the original integrand. The split integration has positive dx dy dz measure after the common exterior prefactor, so the change of variables has unit absolute Jacobian and no extra sign or complex conjugation. The canonical local transverse finite-part action and its vertex completions transport by the same affine change of coordinates. Consequently reflected cap tests have identical signed contributions for each small ε within this prescription. At three-quarter phase the sum of the two matched cap limits is twice the nonzero iterated value, not zero.

The rest of the cube and contributions in the same finite-order coefficient must still be stitched in the actual prescription before claiming a net finite shift or anomaly. This proof identifies the endpoint pair only.

Replay: `python check_reflected_caps.py source_cache.pkl` against the locally rebuilt source described in README.md. The certificate was independently rerun on the trusted cold cache.
