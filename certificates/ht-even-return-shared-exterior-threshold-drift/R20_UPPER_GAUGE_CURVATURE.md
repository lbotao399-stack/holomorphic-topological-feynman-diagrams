# Strict negative upper-source gauge curvature at count 20

Fix t=1/20 in the same shared uncertainty set and physical model
as R21_UPPER_GAUGE_CURVATURE.md. All finite gauges above first
onset have strictly negative raw upper-source gauge curvature at
this physical count. Thus the integer-count cutoff is now r>=20.
No interpolation between integer counts is claimed.

The first four direct charts cover 0<=y<=18/5. All strict height
endpoint signs, negative F_h, negative normalized curvature and
adjacent tube overlaps pass. The shared height tube [1040,1162]/256
for every remaining chart overlaps the last direct tube
[1066,1181]/256. The seven middle cells cover [18/5,91/20], and
the final checker covers [91/20,93/20], each retaining the same
height tube, establishing all junction matches.

The middle and final checks replace each derivative Q by
(G Q-Q_A7 F)/G on the exact F=0 root. They verify G>0 and both
highest-variable cancellations symbolically. Each of eight height
subcells is dropped only if the exact F enclosure excludes zero.
Every remaining cell has negative root-conditioned F_h and a
strictly negative signed curvature cubic divided by a strictly
positive denominator. Opposite signs at full-tube endpoints and
all crossings downward give unique roots. Matching across all
overlapping tubes follows from uniqueness and downward crossings.
Both diagonal signs and the last tube's upper height below 93/20
enclose the physical upper onset and cover every y below it.

Replay with the same sibling dependencies as the r21 proof:

    for j in 0 1 2 3; do
      python r20_early_candidate.py axis_exterior_portable.json "$j" || exit 1
    done
    for j in 0 1 2 3 4 5 6; do
      python r20_middle_candidate.py axis_exterior_portable.json "$j" || exit 1
    done
    python r20_final_root_cubic.py axis_exterior_portable.json

Direct j=4 is not used; it is replaced by the middle and final
root-conditioned certificates. Signs are replayed using exact
rational tests, not the displayed decimal interval summaries.
