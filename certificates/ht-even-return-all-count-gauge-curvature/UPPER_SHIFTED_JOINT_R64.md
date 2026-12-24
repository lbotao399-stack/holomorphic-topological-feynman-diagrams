# Joint shifted-curvature proof for physical counts r>=64

At every finite gauge on the positive physical upper branch, for
integer r>=64 the normalized curvature C=g^3 xi_gg/(2r) is
strictly less than -1. It tends to -1 as g tends to infinity.
Use the shared coefficient/error box of
UPPER_NORMALIZED_SHIFTED_CURVATURE_TAIL.md. This is stronger than
that earlier sufficient tail. The elevated cutoff is not
claimed sharp, and there is no all-gauge claim below r=64 here.

There are 11 early-y cells covering [0,18/5] and 4 last-y cells
covering [18/5,81/20]. They refine the five signed physical
height tubes of UPPER_BRANCH_GAUGE_CURVATURE_FULL.md without
changing any height endpoint. Their common lower endpoint and
all positive-width height overlaps are checked exactly. The
shared y endpoints use literally the same polynomial, same
coefficient/exterior inputs and same reciprocal count t. Each
closed tube is strictly downward in h (F_h<0), so at an
overlapping face the union is strictly downward and the two
roots cannot differ. This is stronger than relying on
geometric tube overlap alone.

The exact endpoint and diagonal signs and the final height
cap below 81/20 show that the connected root from high gauge
crosses h=y inside the covered interval. The archived physical
classification identifies the first-entry upper onset. The
certificate therefore includes the full physical positive
upper branch for all the stated counts, not just a set of
local negative-curvature boxes. Signed virtual parts after
that onset are not physical claims.

Use x=1/h and p=y*x as correlated affine values. After
cancelling the equal A7 and ERR_7_0 multipliers using G=the
coefficient of A7 and the on-root relation F=0, the five
scaled derivative numerators are d,l,m,b,c. Every retained
box certifies d<0 and the shifted signed cubic

    3 l d^2 + 2 t p^2 (m d^2 - 2 b l d + c l^2) < 0.

Discarded boxes have exact F intervals excluding zero.
The sign is that of (C+1)/(t p), since the remaining
denominator (-d)^3 is positive. On physical r>=64 and
finite gauge y>0, t p>0. The auxiliary shifted sign is
valid even at y=0 but C=-1 there by continuation.
Formal real t in [0,1/64] is used for polynomial controls
only, not to claim a physical noninteger count.

## Portable exact replay

The author ran both stages of all 15 cells; independent cold
replay is pending. From the packet directory:

    sh replay_upper_shifted_joint_r64.sh

Required sibling files:

- upper_shifted_early_y_joint_candidate.py
- upper_shifted_last_y_joint_candidate.py
- finite_gauge_portable.py
- axis_exterior_portable.py
- second_entry_onset_portable.py
- axis_exterior_portable.json

Only the pinned JSON is a data input (SHA-256
`9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04`).
Scratch output logs are optional receipts, not inputs. Standard
library Python; live assertions required. The runner locates
its own directory and writes no Python bytecode cache.

The previous r>=2235 packet remains a separate independent
sufficient certificate; this one supersedes its count cutoff
but neither should be read as a numerical determination at
r<64.
