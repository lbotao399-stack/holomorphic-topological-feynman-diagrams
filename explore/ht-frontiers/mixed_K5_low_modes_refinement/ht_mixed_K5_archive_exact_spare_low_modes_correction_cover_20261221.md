# Matched low-angular archive options in one exact CRT replay

Canonical fixed real mixed K5 at Schwinger 2244343341.
No candidate endpoint is credited before cold numerical output.
This uses the physical height-trimmed compact archive from the
separate 20.124502776481 certificate. Mode0 from that certificate
is unchanged and not recomputed. Every other retained compact
geometry, signed spare Fermi table, and mask is identical.

## Positive shape and mode matching

For mode j write (J_j(m)=\int_0^1v^{2j}\sqrt{(1-v^2)(1-mv^2)}dv).
The ratio (J_j(m)/J_j(0)) is the mean of the decreasing
(sqrt{1-mT}) under a Beta(j+1/2,3/2) law. Increasing j tilts by
a positive increasing power of T; hence for j>=1 the ratio is
no larger than (J_1(m)/J_1(0)\le P_1(m)), the already directed
quartic majorant of the original tail-correction suppliers.
The exact constants j=1,2,3 are pi/16, pi/32, 5pi/256
(by one beta integral or the Catalan formula). The existing
correction suppliers retain one factor e_xu e_yu from one n.
For each additional power of n in j=2,3, the physical triangle
gives (n=e_{xy}e_{xu}e_{yu}\le e_{xy}^2).
The remaining effective xy amplitudes for j=1,2,3 are therefore
(pi e_{xy}^2/16, pi e_{xy}^4/32, 5pi e_{xy}^6/256),
respectively, all multiplying the same positive supplier values.
For each p=1,2,3, the pointwise minimum of their partial sum
through p and the previous all-tail correction kernel is an
upper for actual modes1 through p, before the same projected
positive angular bin weights. Monotonicity of the two candidates
allows the existing directed distance endpoint. The exact CRT
rows and positive pair coefficients are shared; three
alternatives accumulate in the same loops with no extra inverse
transform.

## Complete positive composition for each option

Reuse unchanged actual mode0 archive ceiling 1.23926978416218.
Keep all prior direct block and retained/spare rim ceilings;
in the new cover the old full-direct or full-rim ceilings
are requested only as upper bounds on their actual modes0..p
subsets. The physical shapes remain disjoint as in the
exact spare complement. Higher modes above p are now charged
by a whole-shape upper only once, using the independently
proved L² tail. There is no subtraction or actual modal overlap.

Fixed ceilings (exclusive of correction and higher tail):
  1.23926978416218       unchanged archive mode0
   .036867173661350      old9 direct full-angular ceiling
   .02940040403935940    previous nine pure-mode0 blocks
   .03388437320351078    supplemental twelve pure-mode0 blocks
   .00302209298225       retained exterior rim
   .000385870014534      finite full-angular physical spare rim
 18.75209428870560       analytic additive base
Positive full-angular ceilings overestimate the required subsets.
Add the new candidate correction through p and corresponding
higher-mode global ceiling:
  p=1: .015402829196681 for n>=2;
  p=2: .003514466645878 for n>=3;
  p=3: .001211421086464 for n>=4.
Select strictly least valid full bound or keep incumbent.
The existing analytic base is never counted twice.

## Replay

Source ht_mixed_K5_archive_exact_spare_low_modes_correction_20261221.cpp
SHA 6d16c2e8dea6afe08972c36a8b5e608663392db8edab9c425aeffcd45a907577.
Compile g++ -O3 -std=c++17 -fno-fast-math. Same archived mask args:
  ./correction_replay 48 64 32 48 64 960 64 48 32 64 48 960 32 64 0 32 64 992 64 32 0 64 32 992 32 48 0 32 48 992 48 32 0 48 32 992
Only the three old correction CRT passes run; every result uses
the same frozen positive correction input arrays and unchanged
geometry. Expected correction CRT maximum row pairs unchanged:
(278811,746363), (156831,466586), (244792,676953).
