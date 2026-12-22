# Stronger normalized upper curvature: a verified tail and one point

The previously certified universal upper-source result is C<0,
where C=g^3 xi_gg/(2r) at every finite physical gauge above its
first onset. This supplement proves the stronger C<-1 on an
explicit all-gauge count tail r>=2235. It separately probes
one exact point at r=1. It does not settle the remaining global
normalized upper bound or alter the lower-branch result.

Use y=1/g, u=y^2, t=1/r, h=y+xi/r, F(t,h,u)=0,
N=F_h, L=F_u/t, M=F_uu/t^2, K=L/N and J=K_u/t. Here K_u
is a total derivative on the root. Direct differentiation gives

    J = (M - 2 K L_h + K^2 F_hh)/N,
    C+1 = -t y (3 K + 2 t y^2 J).

## Five-slab tail

Reuse the exact signed height charts of UPPER_BRANCH_GAUGE_CURVATURE_FULL.md.
The reciprocal count interval [0,1/64] covers the proposed tail;
noninteger reciprocal counts serve only for polynomial bounds.
Each closed gauge slab has strictly opposite height endpoint
signs and N<0. The closed height tubes overlap and use the same
F, so they track the same upper root at all seams. Diagonal
signs and an exact final height cap h<81/20 place the physical
first onset inside the covered gauge range, as in the original
full-domain proof. These facts do not rely on the decimal
output in the replay.

The supplement checks the following rational strict bounds
K>k and J>j, and enforces all earlier tube/cubic guards:

| y cap Y | k | j | sufficient threshold -2 Y^2 j/(3k) |
|---:|---:|---:|---:|
| 1 | 13/250 | -27 | 4500/13 |
| 2 | 13/250 | -25 | 50000/39 |
| 3 | 11/200 | -20 | 24000/11 |
| 18/5 | 29/500 | -15 | 64800/29 |
| 81/20 | 31/500 | -12 | 65610/31 |

At every finite y>0 on the upper branch, r>=2235 gives
3K+2ty^2J>3k+2Y^2j/2235>0. The largest sufficient rational
threshold is 64800/29<2235. At y=0, C=-1 by continuation,
not a strict inequality. This count threshold is sufficient,
not a proven sharp cutoff.

## Exact point at r=1

At t=1 and p=y/h=2/3, the shared dimensionless root tube is
in the unique-positive physical phase by the archived axis
guards. The exact signed shifted cubic gives C+1<0 throughout
the permitted shared box. Its decimal display is roughly
(-1.177334,-1.016358); the checker uses exact rational signs.
This is one p-slice, no global r=1 claim or "first" statement.

## Portable replay

Through author replay, both entry points and all their stated
guard stages passed; independent cold replay is pending.

    python upper_normalized_shifted_tail_candidate.py axis_exterior_portable.json
    python r1_shifted_curvature_fixed_point_candidate.py axis_exterior_portable.json 0 guards
    python r1_shifted_curvature_fixed_point_candidate.py axis_exterior_portable.json 0 cubic

All use the previously portable finite_gauge_portable.py and
axis_exterior_portable.py siblings; the fixed-r probe also
imports Aff from second_entry_onset_portable.py. The JSON is
checksum-pinned and output logs are receipts, not inputs. The
author used a 768 MiB memory cap, 30 s for the five-slab run,
and 7 s / 8 s for the two fixed-point stages.

## Possible sharpening (not certified here)

The separate K and J interval ranges discard correlations.
Since N<0, the sign condition 3K+2ty^2J>0 is exactly equivalent
to the single polynomial inequality

    3 L N^2 + 2 t y^2 (M N^2 - 2 L L_h N + L^2 F_hh) < 0.

It may be tighter to evaluate this shifted cubic jointly on
the already certified root tubes, pruning only boxes where
F cannot vanish. On F=0, replace each derivative Q by
GQ-Q_A7 F, after checking G>0 and the exact common top
A7/ERR_7_0 multipliers. All cubic terms have the same G^3
factor, so the sign is unchanged. In p=y/h,x=1/h, the
dimensionless shifted expression is

    3 l d^2 + 2 t p^2 (m d^2 - 2 b l d + c l^2),

for the scaled starred derivatives (N,L,M,L_h,F_hh) denoted
(d,l,m,b,c). It diagnoses C+1 directly even near p=0 without
subtracting independent wide enclosures of C and -1. A
positive sign would be a real counterexample only on an
identified physical root box with strict C+1>0. Neither a
failed tube nor a straddle answers the sign. No stronger
integer cutoff is certified by this proposed test.
