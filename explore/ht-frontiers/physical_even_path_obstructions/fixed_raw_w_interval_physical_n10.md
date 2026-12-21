# Certified genuine fixed-w-interval six-width n10 subdomain

Use the actual signed ten-loop graph and fixed source ξ0=1000,g0=1. All five return/path widths run independently over their complete positive axes, exactly eliminated by the unlimited Beta/compact Jacobi formula. Hold the other old active **raw** widths X=Y=Z=1 (these are dimensionless x=y=z=10^−3), and integrate the remaining old raw W over the fixed interval [9/10,11/10]. This is one additional genuinely definite width at fixed old x,y,z, not the full 4D old box and not the fully definite all-positive old w result. Under the same stripped constant C1 and fixed orientation normalization as the unrestricted Beta replay, the exact outward interval is
```
[-36590878193455916526186252618365481237293, -36589464608827058244462506083183482030741]
/ 10000000000000000000000000000000000000000000000000000000,
```
i.e. approximately [−3.65908781934559,−3.65894646088271]×10^−15, strictly negative in the stripped convention. Thus the actual corresponding normalized six-width period is nonzero; no claim of global orientation sign without restoring the same fixed factors, of the x,y,z box, or of transcendental arithmetic is made.

The proof uses the precise same analytic ellipse bound M=21236503186857/10^18 derived below from the pinned signed graph. With X,Y,Z within that box (here exactly 1), the physical W path has length 1/5 and analytic Bernstein ellipse ρ=8. Eight-node Gauss–Legendre integrates polynomials through degree 15, with analytic truncation ≤4M/(5·7·8^15). Round exact isolated nodes to centers at denominator T=10^16, using Cauchy radius 1/4 inside the ellipse around every real W in the interval; the node remainder is ≤4M/(5T), evaluated with exact integer upward rounding. These are final-output pre-normalization errors, not binwise sign guesses.

Every signed quadrature node is evaluated as an exact BigInt numerator over L T a'^14 d'^13 √a' of the actual whole Gaussian/Pfaffian coefficient after compact return elimination. Outward sqrt brackets from integer square root and outward exact algebraic weights are multiplied with the correct sign endpoints. The independently definite interval is the outward tensor sum (orders below) enlarged by both stated exact remainder components. The physical measure here is dW with no compact u weight and no hidden d(w)-to-raw factor. Fixed stripped factors are the same C1=2π/3 and common network orientation/normalization as the prior unrestricted actual fixture. Exact Node work ~12.2 seconds. 

## Receipts and standalone replays

Accumulator and exact outward values:
```json
{"orders":[["-2073049562838032125976074627653160666062","-2073049562838032125976074627653160666061"],["-4463843320823342474567339837417868769824","-4463843320823342474567339837417868769823"],["-6093120644134797667523802139679971474591","-6093120644134797667523802139679971474590"],["-6760952156083275920628966630116219554445","-6760952156083275920628966630116219554444"],["-6473280218879769474453185213394381488731","-6473280218879769474453185213394381488730"],["-5379421400308896110034206968710606946329","-5379421400308896110034206968710606946328"],["-3695578025629111963019430124521461675430","-3695578025629111963019430124521461675429"],["-1650926072444261649121373809280811058609","-1650926072444261649121373809280811058608"]],"acc":"10000000000000000000000000000000000000000000000000000000","lower":"-36590171401141487385324379350774481634021","upper":"-36590171401141487385324379350774481634013","Eg":"689803111879655261873267590999603272","En":"16989202549485600000000000000000000","finalLo":"-36590878193455916526186252618365481237293","finalHi":"-36589464608827058244462506083183482030741","ms":12228,"nonzero":true}
```


## Rigorous norm bound used in the Gauss remainder

Use a single varying-axis Bernstein ellipse ρ=8 and all three other X_i real in the box. Its semimajor about 1 is 13/32. Each old adjugate covariance U_ij, return cofactor d, and contracted covariance numerator V_ij=d(K_0−hhᵀ/J)_ij is affine in the varying axis and multi-affine in the other three. For the contracted numerator this follows by projecting to the constant return-column orthogonal subspace before taking its adjugate. At the eight real corners of the other variables, bound numerator by |P_center|+(13/32)|P_slope| and denominator below by its real part L_center−(13/32)|L_slope|. For intermediate real other variables, multi-affine convex interpolation gives that the ratio is bounded by the **maximum of these paired ratios**, preserving correlation (not a global quotient of loose separate extrema). The same bounds apply to h_j=U_(j,e)/a, h_j/J=U_(j,e)/d, J and 1/J. The compact old covariance is a convex mixture (1−s)K_0+s K_contr; the return row after extracting Q is h_j. An ordinary two-mixed term after extracting θ is bounded by min(|h_i/J| |h_j|,|h_j/J| |h_i|); a return-mixed one after extracting θQ uses |h_j|. A nonreturn current is bounded by |cut|+|h_j|+1002|h_j/J|, and return current after Q by 1002+|J|. Sum the genuine 1240 absolute minor Hafnian contributions with these entrywise bounds. The exact envelope test gives
```
M ≤ 21236503186857/10^18 < 0.000021237
```
for the stripped actual F on every such ellipse, with exact old a,d floors and outward square root/ratios. This does not claim the physical density has a fixed sign; it only bounds its analytic extension.


## Reproduce the certificate

1. From repository root, run `PYTHONPATH=code python explore/ht-frontiers/physical_even_path_obstructions/fixed_raw_w_interval_ellipse_bound.py` to replay the exact entrywise ellipse bound.
2. Run `python explore/ht-frontiers/physical_even_path_obstructions/fixed_raw_w_interval_gauss_nodes.py > fixed_w_nodes.json` for exact isolation and outward weights.
3. Run `node explore/ht-frontiers/physical_even_path_obstructions/fixed_raw_w_interval_exact_sum.cjs fixed_w_nodes.json` for the exact node sum and both directed remainders.

All three checks were independently rerun from the signed graph. The raw W axis of this benchmark is a fixed finite interval with X,Y,Z held, not the already x,y,z-integrated moving-w kernel, not the four-dimensional old box, and not the entire old positive axis. The stripped normalization does not affect nonvanishing.
