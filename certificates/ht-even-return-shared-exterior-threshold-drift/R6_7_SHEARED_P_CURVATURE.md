# Full sheared p proof for physical counts 6 and 7

With the same normalized F and uncertainty box as the r>=7 proof,
strict raw-source gauge concavity holds on the entire finite
above-onset upper branch at r=6 and r=7. Together with higher-count
certificates, this gives the physical integer range r>=6.

Use x=1/h, p=y/h and u=x+(t-1/12)/2, t=1/r. The common u tube
[19/100,29/125] has x>0 on both exact t slabs [1/7,13/84] and
[13/84,1/6]. At t=1/7 it agrees with the earlier physical r=7
chart. Every p cell uses this identical tube. For U=F/h^7,
Bernstein controls and their exact differences prove strict
opposite U endpoint signs and U_u>0, while the analytically
positive even moments give G/h^7>=1. Hence a unique upward root
joins at all p and t seams. Affine pruning omits only cells in
which the exact U enclosure excludes zero. All retained boxes
then certify F_h<0 and a strictly negative dimensionless signed
curvature cubic by the shared root-elimination identity.

The chart edges cover [0,1/4], [1/4,1/2], [1/2,3/4],
[3/4,31/32] and [31/32,1] on both slabs. The penultimate
region uses cuts 3/4,13/16,7/8,15/16,31/32. Both adjoining
checks use identical tubes and exact shared p=31/32, so this
matches the separately verified closed onset chart. Its endpoint
p=1 satisfies F_h+F_y=-h^5 U_x<0. Along all charts
U_x=-h^-5(F_h+pF_y)>0, F_h<0 imply dy/dp>0; the existing
phase theorem identifies the downward diagonal root with the
first-entry physical onset. The physical curvature formula
extends to the normalized one-sided limit at that face.
Noninteger t is used for polynomial bounds only.

Replay all stages with the same dependencies and pinned JSON:

    for part in initial_quarter second_quarter third_quarter final_connection onset_probe; do
      case "$part" in onset_probe) n=2;; *) n=8;; esac
      f="r6_7_p_sheared_staged_${part}_candidate.py"
      for ((j=0;j<n;j++)); do
        python "$f" axis_exterior_portable.json "$j" guards || exit 1
        python "$f" axis_exterior_portable.json "$j" cubic || exit 1
      done
    done

Exact replay logs are r6_7_<part>_exact_replay.log for these same
five parts. Printed decimal diagnostics are just displays; the
passing guards use exact rational signs.
