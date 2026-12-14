# Factorial polynomials for all 45 disks with a separating cut

The [sign table](signs.md) gives 45 supported disks with a
separating cut. This [extension](atlas_cuts.py) computes their
factorial polynomials with the same nine primes as the
[elementary disks](atlas.md). The two lists are disjoint. Each
integral uses the same normalization $1/(512\pi^3)$ after
the [factorial transform](factorial.md). Earlier bounds on the
same disks cannot be counted again.

## The adjusted bound

The number $e$ of interior edges now ranges from 8 to 11,
the exterior weights are at most five and the interior weights
are at most nine. The vertices with no spokes admit a matching
to distinct neighbours with spokes, as checked by the script.
There can now be three spokes at one vertex. Give one modulus
one and the other spokes modulus $1/16$ there, using $1/16$
also when there is just one other spoke. The spoke sum has
modulus between $7/8$ and $9/8$. The same contraction argument
as in the [first bound](atlas.md#one-coefficient-bound-for-all-32-disks)
therefore gives the same bounds on $v$, the harmonic coordinates,
the pairings and the motion column. In the section factor
one power of $v_i$ can still be removed since $10-p_i\ge1$.
The product of inverse Cauchy radii costs at most
$64^{27-e}16^e\le64^{19}16^8$. Hence the bound on each lifted
coefficient is now
$$
  \binom{17}6\cdot15\cdot484^3\cdot28^{11}\cdot6\cdot2^5
                    (3/2)^{16}\cdot64^{19}16^8.
$$
Again this plus $32768$ is less than the product of the nine primes.
The maximum exponent on a single edge is nine, still within four
bits. The diagonal exponents are at most four. Each factorial
weight is at most $(5!)^3$, leaving the absolute mass before
collection below $2^{59}$ as before. The unit check costs an
additional factor at most $6^{19}$, still below the signed
128-bit limit after multiplication. The [receipt](atlas_cuts.json)
compares the unit values with [simplex integration](factorial.json).

The 45 disks have 72,627,923 candidates, with 779,821,056 modular
samples verified. The 7,074,685 nonzero lifted coefficients range
from $-336$ to $432$, attaining both endpoints. The 5,624,758
terms after factorial substitution sum to $-13949044790948$
at unit variables.

Together the three disjoint lists of 32, 20 and 45 disks cover
all 97 supported cases. There are 206,024,912 candidates,
2,208,411,648 modular samples, 33,203,445 nonzero lifted terms
and 25,440,410 terms after factorial substitution. The unit sum
over all 97 is $-56962637710932$.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B atlas_cuts.py /tmp/atlas | cmp - atlas_cuts.json
~~~
