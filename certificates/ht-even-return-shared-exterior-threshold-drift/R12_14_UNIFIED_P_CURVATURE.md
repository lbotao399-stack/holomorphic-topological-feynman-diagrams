# One exact p-chart proof for physical counts 12–14

Use the same F and shared perturbations as R14_UPPER_GAUGE_CURVATURE.md.
The coefficient inequalities run continuously over
t=1/r in [1/14,1/12], but the physical model and root classification
are invoked only at integer r=12,13,14.

Set x=1/h>0, p=y/h, and U=F/h^7 with h=1/x,y=p/x.
On every p-cell the shared x tube [193/1000,29/125] has
opposite strict U endpoint signs and U_x>0, giving a unique
upward crossing, which joins identically across all seams.
The exact root-conditioned box checks certify F_h<0 and
strict negative raw gauge curvature.

At the root, U_x=-h^-5(F_h+pF_y). Along the corresponding
y-parametrized simple root, h_y=-F_y/F_h, so U_x>0 and F_h<0
imply 1-p h_y>0. Consequently dy/dp=h/(1-p h_y)>0. The
connected p interval [0,1] therefore maps to the entire
high-to-onset reciprocal-gauge interval with no fold or gap.
At p=1 the root is on h=y and the diagonal derivative
F_h+F_y=-h^5 U_x is strictly negative. The established physical
all-count phase identifies the downward diagonal crossing with
the upper first-entry onset. At 0<p<1 raw source is positive,
and this chart proves strict concavity at every finite
above-onset gauge. It also gives a finite strict limiting
sign at either chart endpoint in normalized variables;
p=0 itself is infinite gauge and p=1 is zero source.

The first two p cells use expanded symbolic root elimination.
Later cells evaluate the identical formula in factored form:
verify the two highest shared variables have equal coefficient
in each derivative, remove both, and evaluate G Q0-Q_A7 F0.
Scaling the five derivatives by h^(13,12,10,11,12)
cancels the common h^39 from the signed cubic ratio.
Discard a box only if the exact U enclosure excludes zero.
On retained boxes the scaled F_h factor is strictly negative,
the curvature denominator is positive, and the cubic is
strictly negative. All comparisons are exact rational.

Replay with the same siblings as the earlier dimensionless
checks, and the pinned axis_exterior_portable.json:

    for f in r12_14_p_block_initial_candidate.py \
             r12_14_p_block_factored_candidate.py \
             r12_14_p_block_third_quarter_candidate.py; do
      for j in 0 1; do python "$f" axis_exterior_portable.json "$j" || exit 1; done
    done
    for j in 0 1 2 3; do
      python r12_14_p_block_final_quarter_candidate.py axis_exterior_portable.json "$j" || exit 1
    done

Do not use the un-factored first-half diagnostic, which was
timed out before yielding any sign output. This unified
certificate, together with earlier integer-count results,
extends the physical integer cutoff to r>=12.
