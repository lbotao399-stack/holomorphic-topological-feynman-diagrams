# Completing the 52 elementary factorial polynomials

Of the 52 supported elementary disks, the [first 32](atlas.md)
contain all possible positive contributions. Add the 15 negative
densities and the five changing densities of known negative
integral. Their labels are the precise set difference computed
by the [program](atlas_negative.py).

The same [interpolation and integer height](atlas.md#one-coefficient-bound-for-all-32-disks)
apply to these 20 disks. In detail, there are between 9 and 11
interior edges. The interior weights are at most eight, the
exterior weights at most five. There are at most two spokes per
vertex and the vertices with no spokes admit the same matching.
The script checks every one of these properties before applying
the common bound. The nine primes, packing convention and hash
inputs are unchanged. The [receipt](atlas_negative.json) includes
a comparison of every polynomial at unit lengths with the
independent factorial moment calculation.

On 50,651,878 candidates the nine-prime calculation checks
550,047,744 samples. The 8,756,666 nonzero lift coefficients
lie between $-1018$ and $764$, attaining both endpoints.
There are 7,021,510 terms after factorial substitution.
At $r_i=H_{ij}=1$ their sum is $-18630698280406$.

These twenty polynomials are needed when combining integrands
at identical interior graphs. In a combined result the earlier
bounds on their separate periods may no longer be added.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B atlas_negative.py /tmp/atlas | cmp - atlas_negative.json
~~~
