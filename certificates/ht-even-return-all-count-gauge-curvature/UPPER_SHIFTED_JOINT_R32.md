# Joint normalized upper-curvature bound for physical counts r>=32

For integer r>=32, the normalized upper-branch gauge curvature
C=g^3 xi_gg/(2r) obeys C<-1 at every finite gauge above first
physical entry, in the same shared exterior/error box. At
infinite gauge y=1/g=0, C=-1 by continuation. This packet
extends the independently replayed r>=64 proof; it does not
cover any r<32.

Use the exact moderate-count AT and DT height tubes from
MODERATE_UPPER_GAUGE_CURVATURE_BRIDGE.md, with reciprocal count
intervals AT=[1/64,1/40], DT=[1/40,1/32]. Noninteger reciprocal
counts serve as polynomial controls, not physical graphs.
Both bands use the old five archived y slabs, refined into
eight early cells on [0,18/5] and four final cells on
[18/5,17/4]. At each shared y face the exact same polynomial
is strictly decreasing on both positively overlapping height
tubes, so its root is unique on their union. At the closed
count face t=1/40 the corresponding AT and DT height tubes
also overlap positively and the immutable same polynomial
is strictly decreasing on both. At t=1/64 the analogous
AT-to-high-count overlap identifies the physical root wherever
both are physical; the old r>=64 onset cap is below 81/20,
so the possible virtual AT extension to 17/4 is no new
physical assertion.

All exact closed-cell guards are rechecked: signed strict
height endpoints, F_h<0, positive coefficient G, diagonal
signs and final height cap. These join the upper branch
from infinite gauge through its actual downward first
entry using the archived physical classification. The
shifted test keeps t, x=1/h, p=y*x and all shared affine
variables correlated in each retained box. Exactly the
same t/x/p boxes are used for F!=0 pruning and for evaluating
the factored root-conditioned signed cubic; a discarded box
cannot contain any admissible root. The shifted cubic is
strictly negative on all retained boxes, hence C<-1 at
finite physical y>0. Its auxiliary sign at y=0 is not
itself a strict sign of C+1.

## Exact portable replay

Run `sh replay_upper_shifted_joint_r32.sh` from any current
directory with the following siblings:

- r32_40_upper_shifted_early_y_joint_candidate.py
- r32_40_upper_shifted_last_y_joint_pilot_candidate.py
- r40_64_upper_shifted_early_y_joint_candidate.py
- r40_64_upper_shifted_last_y_remainder_candidate.py
- r40_64_upper_shifted_highest_y_joint_pilot_candidate.py
- finite_gauge_portable.py
- axis_exterior_portable.py
- second_entry_onset_portable.py
- axis_exterior_portable.json

The script replays exactly 24 cells, each with guard and
shifted stages. The JSON hash is
`9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04`.
Only that data file is read at runtime. Python 3 standard
library, assertions live. The surrounding r>=64 theorem
and replay remain separate. Author replays passed; cold
replay of this two-band packet is pending.
