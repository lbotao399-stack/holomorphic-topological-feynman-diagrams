# Whole analytical upper and practical cutoffs for 3243333342

In J/4 units the whole fixed real all-ordinary scalar is <4.728,
hence its original Schwinger scalar is <35.102. The mode tail alone
at K=8 is <.000192 in J/4 (original I <.001426); K=12 gives
<.000019 (original I <.000142). These are errors for truncating modes
in the exact physical integral, not for a finite spatial quadrature.

The actual rows (3/2,1/2,1), (1,1,1), (1/2,3/2,1)
are all balanced to W=P0 P3 P5 by retaining a transfer between x and u:
the exact multiplier is exp(±(s_x−s_u))^(1/2), bounded by exp(h_xu/2).
Keeping the original damping of mode k gives rates
(k+1,k+1,k+1/2) for xy,yu,xu. By h_xu≤h_xy+h_yu one may
take respective rates (k+5/6,k+5/6,k+2/3) for an upper. All now exceed
1/2, including k=0. The raw balanced W² star equals 3π/128:
insert (2,2,2) into the ideal-star gamma formula, or remove the
(2/π)^2 factor from the previously verified W² normalization.
Consequently for a pair of rate α the squared Hilbert–Schmidt norm
is at most (3π/128)·2π/(4α²−1), by Cauchy in the invariant radial
kernel. Integrating the triangle by two successive Cauchy inequalities
gives the product of these three norms. With the actual external
128/π^(3/2) and mode factor 1/(k+1), the resulting bound on mode k is

  (3√3 π^(3/2)/4) /
  [(k+1)(4(k+5/6)²−1) sqrt(4(k+2/3)²−1)].

Use this only for k=0,...,7. For k≥8 use the previously proved
centered finite upper (rather than an asymptotic surrogate).
For small-K targets the same exact tail bound stands alone.
The positive angular series and this Hilbert–Schmidt bound both
cover the entire full site measures. Gamma rescaling is 4π^(3/2)/3
from J/4 to original I.

Replay: python3 ht_mixed_K5_3243333342_whole_upper_truncation_20261222.py
