# Two-orientation NN regulator certificate and its sharp data limitation

This concerns only the original compact double-unfocused NN mask (both ordinary radii 1/2 to 2, both marker distances at least 1/2). Let f_u(R), f_v(R) be two independent real retention profiles in [0,1] on the physical larger-ordinary-radius order, each a function of that order's larger radius R. The unaffected graph remains unchanged. Neither branch is replaced by the other.

## Recombination with no new signed integration

The larger-v finite prefix has the eleven certified positive step cells from the already published completed prefix. The larger-u finite prefix has two *reusable* signed receipts: the corrected early triangle through R=5/8, with finite signed prefix [0.0000008038165170397923,0.0000008038167294793926], and the full corrected larger-u prefix [0.0003780925150817444623,0.0003800861244399634526]. Opposite endpoint subtraction gives the residual [5/8,2] interval [0.0003772886983522650697,0.0003792823079229236603]. Both **retained prefix** lower endpoints are positive; the small one's sign for the full kernel is not asserted, because it is below the whole-angular-omission E=0.00001700832822806356.

The same two-rank rational local atlas previously used on the larger-v charts can be recombined with the order of the local norm vectors swapped, not the star definitions: use u's norm vector on the outer panel j, v's on each inner panel i≤j, and positively enlarge the diagonal triangle to its full rectangle. The real normal ratio is at most one, and two Cauchy–Schwarz factors per rectangle bound the absolute full kernel. The exact replay `ht-contact-entry10-NNu-raw-two-band-variation-2026-12-21.py BASE 1 8` exited zero in seconds. The two larger-u cell raw absolute budgets, numerators over 10^20, are 7185716600106419 and 2008230229482376221. Whole larger-u absolute is bounded by 2015415946082482640/10^20; whole larger-v by 1002900120780558562/10^20. These are true abs-before-angle envelope bounds, not sums of signed rows.

## Exact admissibility for both profiles at once

For each of the two u cells and eleven v cells, write m_j=(ess inf f+ess sup f)/2 and ω_j=ess sup f−ess inf f. Let l_j be that cell’s certified tapered-prefix lower and B_j its raw absolute budget in its own physical order. Let L_out=0.0020271723589621010411828 denote the lower for the unaffected non-NN part, obtained by subtracting the *identical NN lower row* 0.0006575436943850257363 from the archival, explicitly additive global lower. This is valid because these are decomposed ledger lower bounds, not subtraction of two unrelated physical enclosures.

Then the complete reweighted graph has the following exact sufficient lower bound:

  L_out + Σ_j m_j l_j − (max_j m_j) E − (1/2)Σ_j B_j ω_j.
   
Use the positive Schur majorant to charge the whole taper tail only once with supremum m_j, and use the raw detector to compare the actual smooth multiplier with its midrange step. This condition allows all positive signed-prefix credit and certifies arbitrary measurable f obeying the specified cell oscillations. Its simple profile-variation corollary, uniform in endpoint positions, is positivity whenever

  (2008230229482376221/10^20) TV(f_u)
  + (360811622755924251/10^20) TV(f_v)
  < 2X,       X=L_out−E=5025410076835093702957/2500000000000000000000000.

Here Σω across cells is at most the variation of that profile; jumps can be included optimistically only at zero-measure boundaries. The condition is not optimal. Examples: an arbitrary constant retention on physical u plus any monotone v cutoff has exact margin 515264792386040565457/2500000000000000000000000; allowing u TV up to 1/50 simultaneously with arbitrary monotone v still has margin 13207235015446510207/2500000000000000000000000; both independent nonmonotone profiles with TV≤16/100 have margin 287326372358492758957/2500000000000000000000000. Separately, arbitrary even nonradial NN-only changes |δ(u,v)|≤2/25 in the multiplier 1+δ have exact positive-real-part margin 675157999641734539707/2500000000000000000000000 by the two raw whole-order budgets. Real reflection-preserving changes give a positive real signed entry.

## Why these receipts do not certify unrestricted monotone u retention

There is a specific data-level obstruction, not a claim of actual sign reversal. In the big u cell [5/8,2], a projected signed density with an early smooth negative bump of mass −0.005 and a later positive bump of mass 0.005+p, where p is any point of its observed positive finite-prefix interval, has the same prefix total and variation 0.010+p strictly below its exact raw budget. It has zero omitted tail, which is allowed by the quoted omission upper bound. A smooth monotone retention falling from one to zero between the bumps keeps the early negative part and removes the later positive part. Keep all other data fixed and the original complete tally in its certified interval; at the reduced tally one subtracts 0.005+p, more than the original global upper. Thus a countermodel to the inference exists even with smooth projected densities and this exact interval/variation information. It is not a counterexample to the original graph. Proving unrestricted monotone retention in both orders would require tighter u-prefix subdivisions, a pointwise positivity comparison between paired orders, or a stronger sign-sensitive estimate of cumulative u mass. No such claim follows from the present inputs.

Exact arithmetic replay for the margins: `ht-contact-entry10-NN-both-orientations-profile-check-2026-12-21.js`. The raw atlas passes are local rational norm work only; no signed integration rerun or orientation symmetrization.
