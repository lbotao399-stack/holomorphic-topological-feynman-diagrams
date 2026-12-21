# Weighted middle-angle upgrade to a nearly quadratic physical spare remainder

The preceding canonical mode-zero spare proof
[ht_mixed_K5_mode0_spare_even_remainder_20261221.md](ht_mixed_K5_mode0_spare_even_remainder_20261221.md) uses t↔−t
to get a quadratic small-angle response, but only the old
balanced bound in the middle angle. Retaining the exact
physical transfer *inside that middle angle too* yields the
following stronger explicit estimate, on the same hypotheses
\(0<h\le\eta/4,\ \eta\le1/4\):
\[
 \left|I_u(h)-8\pi\sqrt\pi Bh\right|
 \le 200h\eta^2(\log(1/\eta)+1/2)+200h^3/\eta^2
      +10^4 h^4/\eta^4+2000 h^{5/2}/\eta+10h^4/\eta^3.
\]
Only the middle piece changes; all other bounds, mode scope,
site powers and disjoint support are exactly those of the
preceding proof. This uses the actual ordinary x-u and half
y-u dampings, not their interchange.

On middle \(\eta<|t|\le\pi/3\) and both retained heights≥η,
the previous balanced spare density is at most
\(10r^{3/2}|t|^{-5/2}dr\,dt\), with the factor 10 coming
from the normalized angular constants.
In that interval \(P_3(u)\le r/(k't^2),\ k'\ge1/2\)
and \(P_0(u)\ge r/4\), so \(P_3/P_0\le8/t^2\).
The exact combined transfer satisfies
\[
 F_xF_y\le2\sqrt2\,r^{3/2}R_x^{-2}R_y^{-1}
                           (P_3(u)/P_0(u))^{3/4}
 \le 15r^{3/2}|t|^{-3/2}R_x^{-2}R_y^{-1}.
\]
Here \(2\sqrt2<3\) and \(8^{3/4}<5\). Keep the weighted
retained pair bound \(K_\eta^{(w)}\le3/(2\eta)\) from
the finite-spare proof. The integrals of \(r^3\) over
\(0<r<h\) and \(|t|^{-4}\) over both middle tails are
respectively \(h^4/4\) and at most \(2/(3\eta^3)\).
The physical prefactor is less than 256. Thus the prior
middle \(1000h^{5/2}/\eta^{3/2}\) may be replaced by
\(10^4h^4/\eta^4\), since
\(256\cdot10\cdot15\cdot(3/2)\cdot(1/4)\cdot(2/3)=9600\).
One may choose the minimum of both independently valid
spatial upper charges; no overlapping correction occurs.

Take \(\eta\asymp h^{1/2}(1+\log(1/h))^{-1/6}\). Then the
first and new middle terms are \(O(h^2 L^{2/3})\) with
\(L=1+\log(1/h)\); inner second moment contributes
\(O(h^2 L^{1/3})\), far piece \(O(h^2 L^{1/6})\), and the
missing ideal angular tail \(O(h^{5/2}L^{1/2})\). This is an
explicit regulator-order upgrade to
\[
 I_u(h)=8\pi\sqrt\pi Bh+O(h^2(1+\log(1/h))^{2/3}).
\]
The given constants are conservative. Use the finite
two-sided physical bound itself rather than this simplified
envelope when it is sharper at specified cutoffs.

A safe matched-algorithm consequence: use the same floor
\(\epsilon\asymp\sqrt{\tau/(1+\log(1/\tau))}\) on all sites,
but **batch** the entire spare below that floor before
charging the retained exterior, rather than omit all
exterior. Approximating the spare by the linear B term with
appropriately directed B coefficient and the displayed
explicit remainder costs \(O(\tau)\) since
\(\epsilon^2(1+\log(1/\epsilon))^{2/3}=O(\tau)\).
The retained cutoff also costs \(O(\tau)\).
The asynchronous count with \(A=\epsilon^{-1}\), collision
tolerance \(a^2\asymp\tau\) and exponential-order cubature
then gives \(O(\tau^{-2}(1+\log(1/\tau))^7)\) outer
locations. The two-site B coefficient solves at tolerance
\(O(\tau/\epsilon)\) as proved in the [asymmetric batching note](../mixed_K5_mode_zero_separation/ht_mixed_K5_batched_spare_asymmetric_complexity_20261221.md) and has
strictly smaller tolerance exponent. This breaks the earlier
common-floor omission-only cubic barrier even with the same
floor on all sites. It does not estimate bit or angular
runtime, give a finite replay of the entire domain, or change
the whole-period interval.

Run the [portable rational benchmark](ht_mixed_K5_mode0_spare_weighted_even_quadratic_replay_20261221.py) with Python 3, no arguments. It uses the independently enclosed coefficient from the [exact Fermi exterior](ht_mixed_K5_B_Fermi_tail_and_radial_complement_20261221.md) and checks actual finite spare enclosures without comparing missing modes or changing the period.
