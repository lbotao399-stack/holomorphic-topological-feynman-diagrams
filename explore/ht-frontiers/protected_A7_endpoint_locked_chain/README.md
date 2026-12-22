# Endpoint-locked continuation of the protected A7 sign

For the same individual held edge (6,7) and all other fixed inputs, \(A_7(\theta)<0\) on every real raw held width **\(\theta\in[0,17/4]\)**. This extends the [certified interval \([0,2]\)](../protected_A7_closed_low_band/README.md) by three closed sign intervals:
\[
[2,5/2],\qquad [5/2,13/4],\qquad [13/4,17/4].
\]
The remaining interval to the separate [certified high-width region](../INDIVIDUAL_PROTECTED_WIDTH_SIGN_FROM_130.md) is not settled here.

Changing only a constant offset in the earlier primitive was insufficient. Instead, fix the full left endpoint coefficient matrix, fit only the new right matrix, and interpolate the two. In each interval, the physical coefficient of the primitive at either endpoint is the corresponding manifest entry divided by \(50\cdot10^6\). Independent comparison of the integer arrays confirmed that the right packet of each interval is exactly the left packet of the next, including the join with the preceding certificate at raw width 2.

Use the previous four directions and \(h_{j,i}\) decomposition. For each patch the first and second weights in the table multiply the left and right integer coefficient arrays, producing \(Q_j\); add total derivatives of \(Q_j/(2s a^{3/2}d^7)\). The common denominator is \(4s a^{5/2}d^8\). 

| Patch | Left weight | Right weight | \(s\) |
|:---|:---|:---|---:|
| [2, 5/2](200_250/) | \(5-2\theta\) | \(2\theta-4\) | \(25\cdot10^6\) |
| [5/2, 13/4](250_325/) | \(13-4\theta\) | \(4\theta-10\) | \(75\cdot10^6\) |
| [13/4, 17/4](325_425/) | \(17-4\theta\) | \(4\theta-13\) | \(100\cdot10^6\) |

The determinants have strictly positive Boolean coefficients on each interval by the exact endpoint checks. The [preceding product majorant and zero-boundary proof](../protected_A7_signed_IBP_theta075_125/README.md) yields the exact integrated identity. Independent cold replay verified all \(65,610\) signed Bernstein guards in each interval, in addition to the endpoint packet hashes. This is a coefficient certificate for the corrected integral, not quadrature or a pointwise bound on the unmodified signed integrand.

Run each script in ordinary Python mode with Python 3 and SymPy: `python3 check.py AFFINE_JSON LAYER_MANIFEST_JSON coefficients.json < U_LAYER_STREAM`. The reproducible authenticated computation of the input layers is unchanged. Raw layers are not embedded here.

## Further endpoint lock

The fourth patch [\(17/4\le\theta\le5\)](425_500/) uses weights \(20-4\theta\) and \(4\theta-17\), with \(s=75\cdot10^6\). The left matrix matches the previous right matrix entry by entry. Independent exact replay passed the strict endpoint and all 65,610 Bernstein gates on the full patch. Thus the connected interval is now **\([0,5]\)**, with a separate high-width result from 130; the gap \((5,130)\) is not resolved by these patches.

### Raw widths five to seven

Two additional frozen endpoint patches [\(5\le\theta\le6\)](500_600/) and [\(6\le\theta\le7\)](600_700/) pass independent exact replay of all 65,610 signs each. The two endpoint weights are \(6-\theta,\theta-5\) and \(7-\theta,\theta-6\), respectively, and both use \(s=25\cdot10^6\). The left-to-previous-right coefficient arrays again agree entry by entry at each seam. This gives strict negativity throughout \([0,7]\), leaving the separate \((7,130)\) gap open.

### Raw widths seven to 41/4

The next two closed endpoint-locked patches are [\(7\le\theta\le17/2\)](700_850/) and [\(17/2\le\theta\le41/4\)](850_1025/). Their weight pairs are \(17-2\theta,2\theta-14\) and \(41-4\theta,4\theta-34\), with \(s=75\cdot10^6\) and \(s=175\cdot10^6\), respectively. The physical primitive coefficient scaling at each seam is unchanged: the canonical shared endpoint vectors agree entry by entry. Independent exact checks passed all \(65,610\) Bernstein guards on each full interval, with explicit positivity tests for both determinants. This gives the connected physical sign certificate **\(A_7(\theta)<0\) on \([0,41/4]\)**. The gap between \(41/4\) and the separate high-width range starting at raw 130 remains open.

### Extension to raw width fourteen

Independent exact replay passed the frozen new patches [\(41/4\le\theta\le12\)](1025_1200/) and [\(12\le\theta\le14\)](1200_1400/). The weight pairs are \(48-4\theta,4\theta-41\) and \(14-\theta,\theta-12\), with \(s=175\cdot10^6\) and \(s=50\cdot10^6\), respectively. Both left vectors match the previous right vectors exactly, and all \(65,610\) exact guards per patch pass. This gives the connected strict negative sign **\([0,14]\)**. The true gap to the separate high-width range beginning at 130 remains \((14,130)\).

### Raw widths fourteen to 33/2

The next [endpoint-locked patch](1400_1650/) keeps the \(\theta=14\) endpoint vector unchanged entry by entry and uses weights \(33-2\theta,2\theta-28\) with \(s=125\cdot10^6\). Independent cold replay verified the determinant endpoint tests and every one of the 65,610 exact Bernstein guards on the full closed patch. Thus the strict negative physical sign holds on **\([0,33/2]\)**; the gap \((33/2,130)\) to the separate high-width proof remains open.

### Endpoint lock through nineteen

The [closed \([33/2,19]\) patch](1650_1900/) uses endpoint weights \(38-2\theta\), \(2\theta-33\) with \(s=125\cdot10^6\). Left endpoint continuity was checked entry by entry, and independent exact replay passed the determinant endpoint guards and all 65,610 sign gates. Strict negativity on this ray now holds throughout \([0,19]\); the unresolved middle gap is \((19,130)\).

### Raw widths nineteen to twenty-six

Independent exact replay passed both [\(19\le\theta\le22\)](1900_2200/) and [\(22\le\theta\le26\)](2200_2600/). The endpoint weights are \(22-\theta,\theta-19\) and \(26-\theta,\theta-22\); \(s=75\cdot10^6\) and \(s=100\cdot10^6\), respectively. Left endpoint vectors match the preceding right vectors entry by entry, with all determinant tests and 65,610 strict Bernstein guards checked per patch. The connected strict-negative interval is now **\([0,26]\)**. The gap \((26,130)\) to the independent right-tail proof is not covered.

### Raw widths twenty-six to thirty-one

The closed endpoint-locked [\(26\le\theta\le28\)](2600_2800/) and [\(28\le\theta\le31\)](2800_3100/) patches use weights \(28-\theta,\theta-26\) and \(31-\theta,\theta-28\) with \(s=50\cdot10^6\) and \(s=75\cdot10^6\), respectively. Canonical shared endpoint vectors agree exactly; both sets of 65,610 strict Bernstein signs independently passed. This extends the connected certified interval to **\([0,31]\)**. No sign is asserted in the entire remaining middle gap \((31,130)\).
