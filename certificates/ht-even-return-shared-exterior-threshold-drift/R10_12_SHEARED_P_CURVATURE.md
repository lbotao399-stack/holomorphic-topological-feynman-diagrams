# Sheared unified p proof for physical counts 10–12

Use the same F and exterior/error box as R12_14_UNIFIED_P_CURVATURE.md.
The exact coefficient inequalities hold for t=1/r in [1/12,1/10];
only at integer r=10,11,12 do we invoke the physical phase theorem.

Set p=y/h, x=1/h and u=x+(t-1/12)/2. The single common u tube
[19/100,29/125] has x>0 and independently checked opposite U=F/h^7
signs at its ends in every one of the 16 p cells. Expanding the
shear exactly for this guard proves U_u>0 and G/h^7>0. At fixed t
U_u=U_x. Every cell therefore has one upward root in the same tube
and the roots join continuously and analytically at all seams.

The curvature stage keeps the shear as an affine expression and
evaluates U=h^-7(F0+(A7+ERR_7_0)G) in factored form. Subcells with
strict nonzero U are omitted; this cannot omit any physical root.
On the remaining subcells F_h<0 and the signed cubic is negative.
The derivative elimination is the same algebra as the earlier
unified proof, with F0,Q0 obtained by stripping the two equal
coefficient variables, then forming G Q0-Q_A7 F0 and dividing by
the indicated power of h. The common signed-cubic factor h^39
cancels. Both stages use exact rational comparisons.

The monotone change of variables follows from
U_x=-h^-5(F_h+pF_y)>0 and F_h<0, giving dy/dp>0. At p=1
the diagonal y derivative F_h+F_y=-h^5 U_x is negative, so the
physical phase theorem identifies the last chart endpoint as
the first-entry onset. For finite physical gauges above onset,
0<p<1 and the source is positive. Thus this covers the entire
upper branch, without any count-specific gauge caps. Together
with the existing certificates, strict negative raw-source
curvature holds at every such gauge for physical integer r>=10.

Replay both stages in each cell, using the existing portable JSON
and common Python dependencies:

    for part in initial first_half third_quarter final_quarter; do
      case "$part" in initial) n=2;; first_half) n=6;; *) n=4;; esac
      f="r10_12_p_sheared_staged_${part}_candidate.py"
      for ((j=0;j<n;j++)); do
        python "$f" axis_exterior_portable.json "$j" guards || exit 1
        python "$f" axis_exterior_portable.json "$j" cubic || exit 1
      done
    done

The wider r8..12 one-stage diagnostic timed out without a sign;
it is neither a mathematical failure nor part of this proof.
