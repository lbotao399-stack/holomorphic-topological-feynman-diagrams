# Sharper explicit high-count onset: r≥1700

For every integer s>r≥1700, the fixed-exterior physical upper branches have exactly one transverse crossing on their common gauge domain in g∈(.2,.5), with no triple intersection for counts ≥1700 in that interval. Their crossing satisfies 0<z_H−1/g≤21/2890000. This is a sufficient mathematical onset, not an estimate of the earliest count. The exact approach from above and uniform asymptotic pair order are unchanged from [the required divided-difference proof](../ht-even-return-all-high-count-crossings/ALL_PAIR_LIMIT.md).

Notation H(t,h,y), t=1/r, y=1/g, root h(t,y) and z_H are as in [the earlier onset proof](../ht-even-return-all-high-count-crossings/PROOF.md). In the same h-range [3.63151−1/32,3.86287+1/32] and y∈[2,5], use t∈[0,1/1600]. Affine Bernstein tests bound all H partials through order four, with −H_h≥3515 and |H_t|≤145832. The same crossing of the two h-faces gives the whole smooth implicit branch, its uniform derivative bounds, and −1+O(tu) strictly negative for the y derivative of the normalized pair secant. The defining high-axis entry in y∈[2,5] is unique by |h_y|<1, and the all-count phase identifies this analytic branch wherever positive.

## Root-conditioned basepoint

On t=0,h=y=z=z_H, eliminate A7 by the exact limiting root identity A7=−z^(-7) sum_{k<7} A_k z^k. For any H partial used at that point, multiply by z^7, substitute A7, and form polynomial Bernstein controls on each of 64 fixed cells in the certified z_H bracket. This is exact elimination of a dependent coefficient, not independent variations of the limiting pure polynomial at its root. In particular H_t/H_h uses the same scaling, and H_h<0. To pass to |y−z|≤eta=1/100000 at t=0,h=z, enlarge the bounds of the relevant H partials by exact eta·z_hi^7·sup |partial_y|. Use the already validated second coefficient F in (2.690,18.035), so h_tt(0,z)∈(5.38,36.07). The global h_ty and h_tty bounds propagate h_t and h_tt horizontally by eta. Using these initial values in the third implicit derivative formula yields rigorous local initial bounds h_t∈(10.43177,12.23709), h_tt∈(5.22250,36.22750), and |h_ttt|<4369. All scripted bounds are exact fractions; these decimals are outward summaries.

## Fourth-derivative bootstrap and secant localization

At fixed y write v=h_t, j=h_tt, k=h_ttt. The fourth implicit derivative is minus the following numerator divided by H_h:
  H_tttt+4H_ttth v+6H_tthh v²+4H_thhh v³+H_hhhh v⁴
  +6(H_tth+2H_thh v+H_hhh v²)j+3H_hh j²
  +4(H_th+H_hh v)k.
On the putative local bounds |v|<13, |j|<42 and |k|<12000, the Bernstein and denominator bounds give an exact uniform majorant K_4 for its absolute value. The exact Taylor inequalities evaluated at tau=1/1700 are strict: |k|≤|k(0)|+K_4 tau<12000, h_tt remains strictly within (0.43502,42), and h_t remains strictly within (10.40707,13). A first-exit argument proves all bootstrap bounds on the whole (t,y) strip, including positive real-count curvature Xi_rr=t³h_tt. These local estimates do not claim a sign of h_tt for y outside the critical strip.

The exact normalized raw secant is z_H−y−tu D(t,u,y) as in [the required divided-difference proof](../ht-even-return-all-high-count-crossings/ALL_PAIR_LIMIT.md). Its globally negative y derivative is certified by |D_y|≤sup|h_tty|/2 on the big chart. At y=z_H±eta, the local convexity and |h_tt|<42 give 0<D<21, via the two nested positive averages defining D. Since 21tau²=21/2890000<eta, the lower face secant is positive and the upper face negative. Hence every unique crossing lies in the narrow strip and satisfies 0<z_H−y=tu D≤21/2890000. Positive h_t there ensures both physical sources are positive. All high-count triples must lie in this same strip by pairwise uniqueness, and strict convexity in the continued real count excludes them. No physical meaning is attributed to noninteger count between integer data.

Replay: PYTHONDONTWRITEBYTECODE=1 python3 check.py | cmp witness.log -
