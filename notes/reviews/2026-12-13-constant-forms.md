# A conserving test for constant two-form symmetry

I checked the [constant-insertion argument](../../explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/README.md)
in the strict field-strength complex. The same argument works in
arity eight with only the one-form-count sector as input. Here the
three singled-out form momenta have to sum to minus the sum of the
five vector momenta. The [row calculation](2026-12-13-constant-forms.py)
enforces this condition and uses a second prime.

## Claim

Consider an integrated, translation-invariant local cochain with an
odd number of two-forms, divergence-free vectors in every other slot
and polynomial symbols. Suppose the Lie action of every constant
two-form vanishes. This follows, in particular, from closure and zero
constant insertion. In arity eight its one-form-count part determines
the entire cochain. In arity ten the parts with one and three forms
suffice. The assertion is equality of cochains modulo total derivatives,
before passage to cohomology.

Subtract two candidates. Suppose their difference vanishes at form
count $w-2$. Insert a constant two-form in the symmetry identity,
keeping $w-1$ form slots fixed. Sending one of these forms to a
vector tests the zero sector. The only surviving terms send a
vector $u_i$ to $p_i\wedge\iota_{u_i}f$ for the constant form $f$.
For the possible response in position $i$ the argument is a covector
modulo $p_i$, so the response is a vector $T_i$ in $\ker p_i$.
Absorbing the slot signs and varying $f$ gives the bivector equation
$\sum_i T_i\wedge u_i=0$. No invariant-theory restriction on the
$T_i$ is needed.

At two and four vector slots choose the corresponding coordinate
momenta. The full equation matrices have ranks $32$ and $1024$.
At six slots use the five coordinate momenta and a sixth covector
$d$ with nonzero entries. Changing vectors by $\operatorname{diag}(d)$
puts the sixth condition in the form $\sum u^i=0$. Compute directly
with its basis $e_j-e_4$ for $0\le j<4$. The other bases are cyclically
ordered, omitting $e_i$ in slot $i$. For every input tuple, expand
the ten bivector coefficients using these bases and eliminate the
resulting equations in the unknown response entries. This gives
$24448$ pivots among $24576$ variables modulo $1000003$.
Back-substitution expresses the final block in terms of 128 free
entries. There is no assumption about lifting this modular solution
space to characteristic zero.

Use the following three pairs of sixth momentum and normalized
potential. Indices of the coordinates run from zero to four.

| $d$ | $a$ |
|---|---|
| $(1,2,3,5,7)$ | $(3,1,4,5,0)$ |
| $(11,17,13,19,2)$ | $(8,2,7,1,0)$ |
| $(-13,-20,-17,-25,-10)$ | $(3,5,6,9,0)$ |

For each pair hold the other two forms fixed and single out this
one. Evaluate its final response on $d\wedge\operatorname{diag}(d)a$.
The five common vectors give a factor $\prod_i d_{l_i}$ on the
basis tuple $(e_{l_i})$. Contract the last response with $a$.
Each evaluation has 1024 rows in 128 free entries. The three outputs
must coincide up to individual signs, absorbed into the variables.
Impose equality between the first and second, then second and third.
The [receipt](2026-12-13-constant-forms.json) gives residual minor
$333421$ of size 384. Thus the rank of the combined system is
$3\cdot24448+384=73728$, its full column count. It is this system,
with rational entries integral at the prime, whose rank transfers.

The three momenta sum to $(-1,-1,-1,-1,-1)$. Consequently this
single nonzero minor gives a dense open set even on the conserving
eight-slot locus. At ten slots specialize the extra two spectator
momenta to a nonzero opposite pair. The same minor stays nonzero
there and thus on an open set with those momenta unrestricted
subject to total conservation. The two extra polarizations never
entered the calculation.

The [total-momentum argument](../../explore/sugra-11d-qme/collaboration/current_complex/README.md#translation-descent-for-the-field-strength-cochain)
allows generic wave tests. In these arities, replacing a form symbol
by its embedding into a free potential slot stays injective after
quotienting by total momentum. Indeed, even omitting that slot,
the other factors give at least five steps of Koszul vanishing.
Eliminate one free momentum, so the remaining vector slots have
independent momenta and embed by exterior multiplication into free
modules. The resulting polynomial tuple is zero if zero generically.
Apply the six-, four- and two-slot conclusions in that order.

This test alone does not prove that a specified potential primitive
or bracket satisfies the constant insertion hypothesis.

~~~sh
python3 -B 2026-12-13-constant-forms.py | cmp - 2026-12-13-constant-forms.json
~~~
