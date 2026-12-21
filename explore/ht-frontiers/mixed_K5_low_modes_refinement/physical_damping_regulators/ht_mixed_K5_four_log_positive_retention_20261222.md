# Four-log signed profile with strictly positive retained weight

In the radial convention 1−ψ(L/δ), let t=s/6 on 0≤s≤6 and set
 ψ(s)=−358907/536544
       +(283675/89424)t
       −(211001/44712)t²
       +(1598009/715392)t³,
and ψ=0 outside [0,6]. This is a bounded compact BV profile.
The exact four moments μ_r=∫ψ(s)s^(r−1)ds for r=4,5,6,7 are
(−1/4,−21/160,−1/6,−143/1610), as follows by
integrating each t^i and multiplying by 6^r. Hence the four
previously established physical Abel log coefficients are matched.

The cubic Bernstein control values are b_k=Σ_(i≤k)
c_i binom(k,i)/binom(3,i), where c_i are its t-monomial
coefficients. Exact arithmetic gives |b_k|<67/100 for all k.
The cubic Bernstein basis on [0,1] is nonnegative and sums to one,
so |ψ(s)|<.67 globally. In particular the retained real weight
1−ψ(L/δ) is everywhere >.33. Since b_0<0<b_3, the profile is
strictly negative near the left endpoint and positive near the right
endpoint: it still enhances some regions while omitting a fraction
of others. It is not a pure omission or a pure enhancement and
does not match the entire Abel germ. No minimum support radius under
the bounded-amplitude constraint is asserted.

Replay: python3 ht_mixed_K5_four_log_positive_retention_20261222.py
