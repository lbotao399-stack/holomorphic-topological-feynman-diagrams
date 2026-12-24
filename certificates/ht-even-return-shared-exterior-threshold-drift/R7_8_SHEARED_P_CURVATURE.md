# Full sheared p proof for physical counts 7 and 8

Use the same F and common uncertainty box as R8_9_SHEARED_P_CURVATURE.md.
The formal t range is [1/8,1/7]; physical claims use integer r=7,8.
At t=1/8 the inverse-height tube agrees with the earlier chart.
For each t and exterior, the closed p interval [0,1] is covered
by exact rational charts in the same shared sheared coordinate
u=x+(t-1/12)/2, x=1/h>0, p=y/h, u in [19/100,29/125].

For U=F/h^7, one rational Bernstein tensor supplies both strict
opposite endpoint signs and U_u>0 via adjacent u-control differences.
G/h^7>=1 by positivity of the verified explicit even moments.
The separate curvature stage encloses U via factored affine
arithmetic, discards only strict no-root subcells, then verifies
F_h<0 and a strictly negative dimensionless signed curvature cubic
on every possible root. Every chart and reciprocal-count slab has
the identical u tube, so the unique upward U-root matches exactly
at all shared p and t faces.

The connected root reparametrizes the entire physical upper branch:
U_u=U_x=-h^-5(F_h+pF_y)>0 together with F_h<0 gives dy/dp>0.
At the closed p=1 face, F_h+F_y=-h^5 U_x<0 identifies the downward
first-entry onset by the all-count physical phase. As h=y>0,
the gauge coordinate g=1/y is regular there; the same curvature
formula supplies the one-sided normalized limit. It remains
strictly negative on the physical positive-source region 0<p<1.
Combined with the higher-count proofs, this covers integer r>=7.

The original final p=[15/16,1] on the entire t slab gave an
inconclusive signed-cubic enclosure, not a physical positive
curvature witness. Use the onset rescue instead: it bisects both
t at 15/112 and p at 31/32, and keeps the same u tube and exact
guards. All four subcells pass and meet both preceding and adjacent
charts on closed seams. Earlier final-quarter j=0,1,2 are unchanged.

Replay with the same dependencies and pinned JSON:

    for part in initial first_half third_quarter final_quarter onset_rescue; do
      case "$part" in initial) n=2;; first_half) n=6;; third_quarter|onset_rescue) n=4;; final_quarter) n=3;; esac
      f="r7_8_p_sheared_staged_${part}_candidate.py"
      for ((j=0;j<n;j++)); do
        python "$f" axis_exterior_portable.json "$j" guards || exit 1
        python "$f" axis_exterior_portable.json "$j" cubic || exit 1
      done
    done
