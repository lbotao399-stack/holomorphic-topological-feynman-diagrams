# Verified literal endpoint contrast and complete enlarged-width dilation chart

Same fixed compensated Gaussian physical F. A=617/400, B=13/8. The literal endpoint paired code in PAIRED_ENDPOINT_ERROR_PROOF.md, exact adapter and exact pad reports:
```
{"rMS":18242,"zMS":99750,"nd":5783,"radialPanels":788,"Cabs":[3.7949364219699437,3.8123384391600412],"angLargest":0.00005018537134907669,"radLargest":0.00012352776836220599,"maxNodalWidth":0.00000429971802861067,"preOmissions":[0.00003464073342414972,0.00005836290787412915],"final":[0.000023640713422762463,0.0000693629278755164],"padLow":0.000011,"padHigh":0.000011,"strict":"POS","scalarMS":1661,"sourcePrepMS":2212,"anchors":60,"elapsed":121870}
```
Independent replay EXIT0 with identical outer intervals, 5,783 source nodes, 788 radial panels and 60 exact anchors. The independent analytic pad ledger gives total absolute omitted error below .000010630178. Therefore .00002364 < F(B)−F(A)<.00006937. The one simple genuine minimum on [A,B] was already established via corrected Hessian + global-radial signed slope joins.

## Critical dilation classification
For each r>1, consider chart [A,B/r] if nonempty and raw D_r(w)=F(rw)−F(w). Let x† be the unique point on the increasing branch of F with F(x†)=F(A), and r_c=x†/A. Then exactly one simple interior crossover for 1<r<r_c; at r_c exactly one transversal boundary crossover at A; none for r_c<r≤B/A; chart empty beyond. Proof: same-branch contrasts have sign given by branch monotonicity, and all crossings straddle the unique minimum; there D'_r=rF'(rw)−F'(w)>0. Since F(B)>F(A), B is strict global maximum on [A,B], so D_r(B/r)>0 on each nontrivial chart. At r_c the increasing branch has positive slope and F'(A)<0, giving boundary transversality. At r>r_c any straddling candidate has F(rw)>F(A)≥F(w); endpoint r=B/A is singleton with positive contrast.

Lower bound r_c>10299/10000: calculate exact current endpoint contrasts using critical_lower.cjs. Results D_r(A)<−.00000026799998, D_r(B/r)>.0000329154 for r=1.0299. Left depth F(a_0)−F(A) upper via backward integration of lower Hessian on left exterior from pinned F'(a_0) upper; both interior negative anchors give F(L_*)−F(A)<−.00002040364 before forward continuation. Then split upper-slope integral on [L_*,rA] at fixed rational candidates: use forward from negative anchor and backward or forward from wP=160/101 as required; strict gate computes the minimum over these valid upper bounds. Right depth uses strict F' lower exterior and upper Hessian backward from U_* plus anchored positive slope. These gates rely on already frozen repaired panels and two targeted gradient anchors, not on the endpoint sign itself.

## Exact analytic critical-r upper bound
For v≥576 and w∈[b,B], b=500/313, K_n=4 binom(n+4,4) w² (2w)^n v³/(v+1+w²)^(n+5) H_n. This is the same Beta(n;4,n+1) kernel ratio and native H_n from repaired panel checker, after du/dv. H_n=Δ+E[B_(n+5)(zX)] with z=w²/(1+w²+v)<1/192. B is the Gamma average of the scalar P at scaled positive input, so z H_n′≤H_n/2 from the exact decreasing P(s)/√s= (2/π)∫(1−e^(−x))√x/(s+x)² dx, and H_n″≤0 by the same positive Laplace formula. Equivalently these are the beta-prime row inequalities mD1≤H_n/2 and m(m+1)D2≥0. The exact source width recurrence yields w² K_n″/K_n≤(n+1)(n+2)+(2n+5)=n²+5n+7: the α polynomial is ≤(n+1)(n+2), β≤2(2n+5), and the D2 coefficient −4(1−z)² is nonpositive. The existing upper K′/K≤(n+3)/w and C≤1.73, |C′|≤.284, |C″|≤.532 then give (K_n C)″≤K_n h_n with h_n=(1.73/b²)(n²+5n+7)+(.568/b)(n+3)+.532.

For n=0, Δ_0=0 and B_5(s)≤5s from numerator [0,1890,5580,7650,5760,2304,384] over 384(1+s)^6 by coefficient comparison. Exact native moment ∫√X ρ_0=256/525<1/2 from bank row ([6,4,0,0], D=240, N=96), so H_0≤(5/2)B/√v. For n≥2 use H_n≤1 and v³/(v+1+w²)^(n+5)≤v^(−n−2). Integrate the elementary powers. For n even≥2 successive integrated upper terms H-tail ratio is ≤(14/5)(13/6)(2B/576)^2<1/5000 (quadratic h_n ratio ≤13/6 and linear smaller). All-mode terminal integrated Hessian upper <.0132, exact critical_upper.cjs. Now right finite retained H≤.232 by all three corrected direct panels, whole matched omitted mode ≤.001587, true anchored F′(b)<.00250767. Upper F′ on [b,B] is therefore <.00931. If x†≥b, strict endpoint height >.00002364 and mean-value bound imply x†<B−.00002364/.00931. If x†<b, same conclusion follows from exact b<B−.00002364/.00931. Thus 1.0299<r_c<3021022/2872135<1.051839. This is a finite-width theorem, no global extrema/crossover count. 

## Independent exterior replay and joining

On [617/400,25/16], the direct retained integral and analytic omitted terms give F' at most -0.000796307700445484. On [500/313,13/8] the strict lower bound is 0.0012713215575965939. The join programs consume conservative exact decimal envelopes for each panel's center Hessian and third-derivative interval and use the sign of piecewise polynomials to integrate a rigorous lower Hessian from the known core slopes. The packet extends the [corrected eight-panel certificate](../CORRECTED_EIGHT_PANEL_SIMPLE_MINIMUM_AND_DILATION.md); the [narrow bracket](../TARGETED_REPAIRED_MINIMUM_BRACKET.md) places the unique minimum in (1.57025,1.582625). No global-width monotonicity is asserted.

The raw compensated-source equality branch has no reversal. For its two widths w and y=rw, differentiating F(y)=F(w) gives d log w/d log r=−rF'(y)/(rF'(y)−F'(w)) in (−1,0) and d log y/d log r in (0,1). The limits are (the minimum,the minimum) as r decreases to 1, and (A,x†) at r_c.

## Run the certificate

Run Node from this folder. The native data are not redistributed; generate the same Catalan bank using the public script from the parent directory. SHA-256 of bank.json: bb7209a059a69b8d6fe5302e5eeb6b388d57c68046be5c28d5d658d654e2ef37; SHA-256 of the public scalar module: 3490a62ae77ed27497850d93a51ddd238d7edc859c138acee82a9d13eee974b8. Each of the five exterior panel invocations independently checks all 51 retained modes, 404 higher parities, 106 row checks, and 24 anchors.

```sh
node ../export_native_bank_for_medium_block.cjs > bank.json
node left_head.cjs
node left_omissions.cjs
node right_head.cjs
node right_omissions.cjs
node left_exterior.cjs bank.json 0
node left_exterior.cjs bank.json 1
node right_exterior.cjs bank.json 0
node right_exterior.cjs bank.json 1
node right_last.cjs bank.json 0
node left_join.cjs
node right_join.cjs
node endpoint_error.cjs
node paired_endpoints.cjs bank.json "$PWD/../certified_scalar_source_table.cjs"
node critical_lower.cjs
node critical_upper.cjs
```

An exceeded wall ceiling is inconclusive; rerun on a less loaded machine rather than interpreting it as a sign. Full finite chart proof only, and no steady-state or arbitrary source inference is made.
