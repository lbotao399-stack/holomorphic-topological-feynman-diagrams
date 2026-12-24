# Complete stronger normalized upper-curvature certificate at physical r=1

At the exact physical count r=1 and in the same shared exterior
and coefficient uncertainty box, the physical positive upper
root satisfies C=g^3 xi_gg/(2r)<-1 at every finite gauge above
first entry. The normalized one-sided onset limit also lies
strictly below -1. At infinite gauge C tends to -1, so the
global upper bound is sharp for this fixed count. This packet
does not prove a new integer range or any sign for a clipped
zero continuation.

Use the same F at fixed t=1, h=y+xi/r, y=1/g,
p=y/h, x=1/h, and w=x+31/120. With N=F_h, L=F_u/t and
M=F_uu/t^2 for u=y^2, the shifted curvature has numerator
3 L N^2 + 2 t y^2(M N^2 - 2 L L_h N + L^2 F_hh), up to
strictly positive factors on the upper root for finite y>0.
The scaled factored elimination GQ-Q_A7 F uses the exact
shared equal multipliers of A7 and ERR_7_0 and G>0, so it
preserves the cubic sign. The proof encloses that signed
polynomial directly, not the difference of a wide C
enclosure and -1.

## Coverage and exact seams

1. Ten high-gauge fixed-y cells cover [0,4]. Every tightened
   height bracket is nested inside the corresponding archived
   physical upper-root bracket, whose strict signs and negative
   F_h are rechecked. For y<=3 these are frozen exact parent
   brackets; for 3<=y<=4 the code reconstructs the same
   archived parent brackets by the original directed bisections.
   Thus all root identifications are inherited from the two
   archived high-gauge proofs, which can be replayed as packaged.
   At y=0 the shifted auxiliary sign is strict, while C=-1
   by the limiting identity, not strict.
2. Starting at p=1/5 the strict compact height bracket
   14<h<18 gives y<18/5<4 and lies in the unique-positive-root
   physical phase. This connects to the same already checked
   high-gauge root. The compact p intervals are consecutive:
   first eight p=1/5..7/16, five middle p=7/16..19/32,
   eight connection p=19/32..23/32, two tightened halves
   p=23/32..3/4, and sixteen final p=3/4..1.
3. The original closed broad compact tubes are those of
   R1_AND_ALL_PHYSICAL_COUNTS_CURVATURE.md. Adjacent tubes
   overlap positively; they use literally the same U=F/h^7
   in w at the shared p face. The broad guard verifies
   U_w>0 through each old tube. Hence the union is strictly
   increasing and the exact roots coincide. The deterministic
   exact endpoint search only replaces strict endpoints by
   stricter inward endpoints whose signs have been checked;
   the root stays in the same inherited tube. For the two
   formerly inconclusive p=23/32..3/4 halves, the preceding
   broad j=4 guard is replayed as a seam check only; that old
   cubic is NOT rerun. The replacement proves both half-cell
   shifted signs separately on their own nested root tubes.
4. On the whole compact chart U_w=-h^-5(F_h+pF_y)>0 and
   F_h<0 imply strict dy/dp>0. For p<1, h-y>0, so no
   physical first-axis crossing precedes p=1. The final
   closed p=1 guard rechecks the exact signed archived
   first-axis bracket y in (22441/2048,94519/8192); there
   the diagonal derivative F_h+F_y=-h^5 U_w<0 identifies
   the physical downward first entry. The shifted sign is
   still strict at this closed face, giving the one-sided
   normalized limit in a regular finite physical gauge.

## Exact portable replay

    sh replay_r1_full_shifted_upper_curvature.sh

The script resolves its own directory; require all sibling checker
files named by the script, finite_gauge_portable.py,
axis_exterior_portable.py, second_entry_onset_portable.py and
axis_exterior_portable.json. The pinned JSON SHA-256 is
9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04.
Only that data file is read by the checkers. Python standard
library only, live assertions required. Printed decimal
displays are not used for any sign inference.

The runner has two archived high-gauge replays, 49 paired
stronger-sign cells (10 fixed-y, 39 compact), and one extra
ordinary broad guard (no cubic). All author replay stages
passed; complete independent cold replay is pending.
The old broad j=4 shifted straddle is preserved as a
diagnostic, not an input or a counterexample.
