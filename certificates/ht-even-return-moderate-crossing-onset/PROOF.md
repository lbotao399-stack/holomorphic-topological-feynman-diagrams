# Root-conditioned moderate-count onset: r≥400

For every pair of integers s>r≥400, the fixed-exterior upper positive-source branches cross exactly once transversely on their common physical domain in g∈(.2,.5), with reciprocal gauge 0<z_H−1/g≤1/8000. No three branches at these counts intersect in that gauge range. For r<s<q the reciprocal crossing locations remain strictly ordered y_(r,s)<y_(r,q)<y_(s,q), with the opposite gauge order. This cutoff is a sufficient bound, not a claim about the unclassified lower pairs.

## Correlated critical initial derivatives

Use t=1/r, y=1/g, h=w+y and the exact normalized H as in the earlier all-pair certificates. Eliminate A7 via the exact limiting root equation at t=0,h=z=z_H before forming any products or ratios. Multiply derivatives by z^7 to clear the elimination. In each of 64 exact z cells, employ one correlated affine variable for z and an independent affine delta in [-1/6000,1/6000] for y−z. Polynomials and rational expressions are evaluated with exact outward dyadic affine remainders, as in the divided residual proof. In particular use the reciprocal of the shared negative H_h (with interval-safe sign and reciprocal remainder). This directly proves basepoint intervals h_t∈(10.5400,12.1096), h_tt∈(13.8297,23.7132), h_ttt∈(-550.796,81.564) uniformly in that critical strip; there is no independent recombination of separate derivative boxes at this step. It also gives −H_h(0,z,y)>6914 for every y since the pure t=0 derivative is independent of y.

## Global implicit chart and local continuation

Over t∈[0,1/400], h∈[3.63151−2/25,3.86287+2/25], y∈[2,5], exact Bernstein controls supply absolute H-partial majorants through order four. The base −H_h at actual z and the first-order derivative difference bound give a uniform negative H_h across h∈[z−2/25,z+2/25], bounded above by −3045. To give opposite signs at the h-faces, first expand H(0,z±delta,y) around the exact root, with pure quadratic error ≤sup|H_hh|·delta²/2; the exact residual still dominates sup|H_t|/400. Thus the smooth solution h(t,y) exists uniquely in this chart, with uniform derivative bounds including |h_tty|≤77550 and |h_y|<1. The all-count phase and strictly decreasing h(t,y)−y identify its unique high axis entry and the existing physical upper branch throughout the common positive domain.

For positivity of real-count curvature, bootstrap |h_t|<49/4, |h_tt|<40 in |y−z|≤1/6000. Within this putative tube, |h−z|≤(49/4)t as h(0,y)=z. Thus the sharper local lower bound −H_h≥5069 follows from the same root basepoint and partial derivative bounds. The exact fourth implicit derivative identity from [the previous explicit onset proof](../ht-even-return-sharper-crossing-onset/PROOF.md) bounds
  |h_tttt| ≤ M+C |h_ttt|
where M and C are the script's rational functions of the H partial majorants and the improved denominator. Grönwall, or direct integration of this scalar linear inequality, yields
  |h_tt(t,y)−h_tt(0,y)|
  ≤ |h_ttt(0,y)|(exp(Ct)−1)/C + M(exp(Ct)−1−Ct)/C².
The checker bounds the exponential by the degree-20 Taylor polynomial plus geometric majorization of its positive tail; no float is used in the signs. At t=1/400 the resulting strict bounds are 0.36035<h_tt<37.18253 and 10.44001<h_t<12.20954. The initial bounds and strict margins contradict any first exit from the two caps. Hence h_tt>0 throughout this common critical strip and the auxiliary continuation has Xi_rr=t³ h_tt>0. Only integer r labels a physical graph.

For s>r, t=1/r,u=1/s, the raw divided difference is z−y−tu D, where D is the nested positive average of h_tt obtained in the all-pair proof. Its y derivative is strictly negative on the full chart since tu sup |h_tty|/2<1. On both critical-strip faces 0<D<20; as 20tu≤1/8000<1/6000 the two face signs are strictly opposite. The unique crossing therefore has y<z and lies in the strip. Positive h_t there puts both sources strictly inside their physical positive domains. Convexity of the raw continuation in count rules out three equal values and orders the adjacent secants (the long secant is the strict weighted average of the two shorter ones). This proves the stated strict reciprocal crossing order.

Replay: PYTHONDONTWRITEBYTECODE=1 python3 check.py | cmp witness.log -
Scalar only, one CPU; no raw grids, moment build, or quadrature.
