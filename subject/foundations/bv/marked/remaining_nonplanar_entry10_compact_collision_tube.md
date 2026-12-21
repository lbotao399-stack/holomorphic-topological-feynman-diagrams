# Entire regular compact collision tube

This certificate bounds the absolutely integrated **symmetrized** source
on the full set in compact region A with |u−v|<=delta, before evaluating
any elliptic moments. It is a true relative-position tube in the three
physical coordinates, not the log-only meridional tube and not a bound
on the sign of its complement. Compact region A and the removed signed
radial bands are invariant under exchanging the vertex labels. Thus
symmetrizing the integrand preserves any of these domain integrals.

With the original local star factors U(u), V(v), set W(u)=z_u U(u).
The source before Haar averaging has the factor
z_p (z_u+z_v)(t_u−t_v) W(u) V(v). Its symmetric part is

  z_p (z_u+z_v)(t_u−t_v)[W(u)V(v)−W(v)V(u)]/2 .

In particular the source vanishes quadratically as the vertices collide,
not just after the angular average. For radius band a=|u| and marker
band b=|u−p|, write K for the bound on
sup|V| sup|grad W|+sup|W| sup|grad V| over the segment and its endpoints.
All ordinary/marker distances on the segment differ from a,b by at most
delta, so the derivative bounds are valid on their expanded positive
distance boxes. Treat the basic complex coordinate z, its conjugate and
the real top projection as functions with modulus bounded by radial
distance and gradient norm at most one. The marker coordinates are
bounded by one and fixed during this derivative. The ordinary and
marker radii are 1-Lipschitz and 1+ordinary+marker is 2-Lipschitz. Apply
the product rule to the original exact Laurent polynomials. Therefore
the symmetrized numerator magnitude is <= (a+delta) K delta^2.

The normalized vertex measure is 1/32 times
a^2 c^2 da dc dOmega_u dOmega_v, with normalized spheres. At fixed u
and c, integration against unrestricted v directions subject to the
collision tube gives exactly

  integral 1{|u−v|<=delta} dOmega_v/|u−v|
     = (delta−|a−c|)_+/(2 a c),

provided delta<=a+c, which holds here. This is the elementary uniform
cosine integral. Removing polar masks only increases the upper bound.
Integrate out c using the triangle mass <=delta², the factor
c(a+delta)<= (a+delta)^2, and replace dOmega_u by b db/(2a) after the
bounds are independent of its azimuth. The resulting upper bound is

  delta^4/128 * integral da db b(a+delta)^2 K.

The checker subdivides the entire focal-trimmed ordinary range a in
[1/8,8] and b>=1/8; it uses exact rational rectangle upper bounds, with
all focal and radial lengths expanded by delta before derivative
evaluation. It bounds the full A chart (including earlier signed
subregions); therefore one may use it as an absolute bound on the
unaccounted A portion of the same tube, provided it is explicitly
excluded from further cubature rather than double counted as an interval.

Guarded absolute bounds:
  delta=2^−10: 7.6632305062040e−6;
  delta=2^−12: 2.8271071664319e−8;
  delta=2^−14: 1.0887142020963e−10.
Replay [the exact box checker](remaining_nonplanar_entry10_compact_collision_tube.py)
with arguments `K 12`, where K is 10, 12 or 14. The independent cold replay reproduced the K=12 bound. These numerical outputs use rational
coefficients and endpoints; reported exponents are rounded upward.
