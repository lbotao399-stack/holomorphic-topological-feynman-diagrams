# [8,10] middle-only precision in D³G; not run

Existing late stage is separable and already verified. This candidate
checks only the middle with precisely the same rational initial
partition, endpoints and bisection rule. The old straddle box lies at
h∈[1,1025/1024]. Avoid midpoint dependency there and through h≤9/8 by
degree-60 directed interval Horner from the same exact moments.
First omitted odds/evens n=61,62 give degree≤3 derivative envelopes
  2*62*(61/2)^3*(9/8)^61/30!, 63*31³*(9/8)^62/31!.
Two-step ratio ≤(64/62)*(63/61)^3*(2/63)*(9/8)^2<1/16,
decreasing, multiply sum by 16/15. Uniform bound <1e−12.

Above 9/8 use exact directed D³G at the midpoint (degree-four
in D applied to H), instead of the previous broad ±75 mass slope
bound for h derivative of D²G. Still n≤120, first omission n=121,122
as before but power (n/2)^4; two-step ratio
((n+3)/(n+1))*((n+2)/n)^4*18/(n+2) < 1/6 from n=121.
Thus sum ≤(6/5)*(2*122*(121/2)^4*3^121/60!+
123*61^4*3^122/61!) <1e−12. Derivative coefficients exact
before directed rounding. The analytic second-derivative remainder
is unchanged, as is the j≥37 discarded tail, and every acceptance
still requires H>0 and J+, J− or DJ− on the whole cell.

Fresh local run after separate Go, manifest first, timeout+kill
25+1s/512MiB. No fallback, first terminal nonpass/cap stops.
  (ulimit -v 524288; timeout -k 1s 25s python3 -IB check.py)
Original unresolved tuple is preserved here; original full local
saved log SHA256 2ffbc72c82bae88831e1199e3d5199d4566d4afb099195472910f3542519c126.
Global [8,10] peak theorem requires this middle cover AND the
independently certified late guard and analytic early guard.
