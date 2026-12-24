# Positive rational coefficient series for physical product-rim B_star

Canonical fixed real mixed K5, physical product-height cutoff. The
coefficient B_star is the exact two-site integral in
ht_mixed_K5_physical_product_height_cut_20261221.md (SHA
8dc5bdd9eda995522d35ffeda4cfd9ad7e207d6dc3c9574f125cb29081429af9).
This is not an evaluation of the complete fixed period.

In Fermi coordinates t in (-1,1), q in R, use
  dnu = sqrt(1-t²) dt dq/[8 pi(cosh q+t)],
  dnu_star = cosh q dt dq/[8 pi(cosh q+t)].
The second follows on multiplying the first by R^-1. Write s=2k+1,
w_k=Cat(k)/4^k, and define for j,l>=0
  L_{s,j,l}=sum_{m>=0, m+j even}
    Beta((m+j+1)/2,(s+3)/2)
    Beta(l+1/2,(m+s+j+1)/2),
  Lstar_{s,j,l}=sum_{m>=0, m+j even}
    [Beta((m+j+1)/2,(s+2)/2)/pi]
    [Beta(l+1/2,(m+s+j)/2)/pi].
Then the exact positive series is
  B_star = (1/128) sum_{k,j,l>=0}
      w_k binom(s+j-1,j) binom(s+j+2l-1,2l)
      L_{s,j,l} Lstar_{s,j,l}.
All finite partial sums are rational, even though the physical
coefficient after normalization is 8 pi sqrt(pi) B_star.
The starred beta arguments are half integers on both sides, and
their pi product cancels the prefactor in the unstarred formulation;
unstarred beta factors have a half-integer and an integer.

The proof repeats the positive parity expansion from
ht_mixed_K5_mode0_spare_leading_B_series_and_enclosure_20261221.md,
but the affected site's weight removes sqrt(1-t²) and multiplies
by cosh q, decreasing the two beta arguments as above. These shifts
preserve every parity selection; otherwise all coefficients are
unchanged. For absolute convergence before parity selection,
reflect each t,q separately to its absolute value in the
denominators of the geometric expansions. The signed distance
kernel series is then majorized by exp(-h_reflected) with
h_reflected >= ||q|-|q'||. The ordinary reflected q weight decays
at least as sech(q) times a finite constant, since
cosh q-|t| >= cosh q (1-|t|) and
sqrt(1-t²)/(1-|t|) is integrable. The starred reflected q weight
is proportional to cosh q log[cosh q/(cosh q-1)], logarithmic at
zero and bounded at infinity. Convolving these one-dimensional
majorants with exp(-||q|-|q'||) gives finite integral, proving
the parity cancellations and termwise expansions justified.
No use is made of total mass of the starred measure alone,
which is infinite.

An outer k-tail bound is available independently of the inner
truncations. Relative to hyperbolic area, the starred density is
  rho_star=(1-t²)^(3/2) cosh(q)/[8pi(cosh q+t)]
           <= 3sqrt(3)/(32pi).
Indeed on t<0 replace the last quotient by 1/(1+t) and maximize
(1-t)^(3/2)(1+t)^(1/2) at t=-1/2; on t>=0 the bound is easier.
Use unstarred total mass 1/4 and int H^-s dA=2pi/(s-1) for s>1.
For M>=1 the full outer k tail from M onward is therefore bounded by
  (3sqrt(3)/256) w_M (2M+4)/(3M).
This uses w_k-w_(k+1)=3w_k/(2k+4). It does not by itself bound
inner truncation losses in j,l,m; no upper is inferred from
monotone sampled convergence.

Exact Fraction replay:
python3 ht_mixed_K5_product_cut_Bstar_positive_series_20261221.py 5 20 32 48
python3 ht_mixed_K5_product_cut_Bstar_positive_series_20261221.py 8 28 40 64
The latter bounded run takes a few seconds and yields
  B_star > .027645582452445,
  physical linear coefficient > 1.231517366069361.
These are standalone certified lower estimates, improving the
earlier comparison to the unstarred lower .599944...; the prior
independent upper 2.588 on the physical coefficient remains valid.
No numeric recognition or new whole-period enclosure is implied.
