# Exact global zero with nontrivial original elliptic azimuth: reflection-invariant source

The very same original six-loop graph and angular integration of the [signed azimuth calculation](hepp_w5_angular_coalescence.md) provides a sharp distinction between an intermediate angular period and its fully integrated value. Give vertices 0,…,7 the balanced rational source

    (−3,1,−1,1,−1,1,1,1).

The genuine original graph involution (1 5)(2 4) fixes all injections, as well as the omitted axis and both virtual vertices. Its edge permutation swaps 01↔05, 02↔04, 12↔45, 23↔34, and 56↔61; it fixes 03,07,73. The five transpositions give odd sign in the ordered original projective measure. Reversing intrinsic directions on transported bare links does not add another sign (their oriented cycle column and transported electrical current each reverse, so any affected product does not). The complete original projective bare kernel therefore vanishes identically at this source, by change of positive-domain Schwinger coordinates and absolute integrability. This is an exact full cancellation, not just of one leading coefficient.

Its physical signed azimuth nevertheless stays elliptic and nonexact. On the cross-contracted slice the exact p,r-fraction integrated tensor only depends on the **sum** of the original sources at 1,5: all retained holomorphic slots exclude the cross link, and limiting currents elsewhere are independent of how total current is balanced within the contracted pair. Thus the independent original grounded leading check from the earlier source (−3,2,−1,1,−1,0,1,1) applies unchanged. The new direct replay explicitly uses the symmetric source and checks that common leading value.

Fix axis length 1 and z₁ so both its distances to the axis endpoints are 1. Give z₅ both terminal distances 1+τ, keeping its axial coordinate at the midpoint, with perpendicular radius r₅(τ)=sqrt((1+τ)²−1/4). The first terminal radius stays sqrt(3)/2. At τ=0 the cross-collision coefficient of α_51=2 vanishes by reflection; the companion contracts 629,438 distinct leading Wick monomials to check it is exactly zero. Its first derivative along the prescribed z₅-radius perturbation is, in the earlier raw common-normalization convention,

    −811063244133487325 / 7838208.

For exact derivative evaluation, a Laurent-perimeter star monomial with exponents for the two varied distances j,k and perimeter exponent m has derivative 3^m(j+k+2m/3) here. The direct 05 distance propagator contributes derivative −2β_05, the other star and all direct Gamma factors stay fixed, and the sign is pinned to the original time chart. The derivative is exact rational arithmetic with the same checked no-carry and signed int64 bounds as the other source. The representative leading grounded-Wick value, before this dual projection, is 42245614415593692005022433 / 35708789765670874708428836850588.

Along this path δ=(r₅(τ)−sqrt(3)/2)²=(4/3)τ²+O(τ³). The α_51=2 logarithm begins at δ logδ, multiplied now by a coefficient with nonzero first derivative in τ. Its signed sum therefore has a nonzero τ³ log|τ| coefficient; all α_51>2 logarithms begin at order τ⁴ log|τ| or higher, and analytic terms cannot cancel this. The angular differential is on the same genus-one quartic and is of second kind, so the surviving oval period proves genuine nonexactness before the remaining integrations. The exact zero comes only after accounting for the full reflection-related shape domain; one cannot identify the global period's arithmetic from the elliptic intermediate.

Replay: [`hepp_w5_angular_reflection_zero.py`](hepp_w5_angular_reflection_zero.py), with `../cores` on `PYTHONPATH` and pinned `odd_three_point.py` (a2a2f09724735498075b8050a9ec0b02d33f87c7), NumPy, SymPy. The original 13-edge source/edge involution and all exact rational results are checked in code. No numerical cancellation or integer-relation fitting is used.

