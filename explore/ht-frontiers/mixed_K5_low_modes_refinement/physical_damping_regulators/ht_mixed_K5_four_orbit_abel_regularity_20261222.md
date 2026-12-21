# Abel damping in the actual four mixed paired K5 orbits

Use the verified positive paired angular modes of the pinned
four-orbit q=5/2 slice. In normalized J/4 (no canonical analytic
base), write R_K for modes k≥K and let F(t)=Σ_(j≥1)a_j exp(−jt),
t≥0, with j=k+1 and a_j=R_(j−1)−R_j. This damping acts only on
the actual geometric series of the physical paired angular kernel:
write J_k(m)=∫_0^1 w^(2k) sqrt[(1−w²)(1−m w²)] dw,
then it replaces 1/(1−n w²) by exp(−t)/(1−exp(−t)n w²).
At t=0, F is the corresponding undamped fixed period J/4.

The checked centered tail theorem, with a=K+1/2, supplies
 R_K=C a^-5+D a^-7+O(a^-9),
where C=(7/75)√π is common and the four D/√π in order
2244343341,3234342342,1344344331,2334343332 are
 −257/2100, −95/588, −1439/14700, −2591/14700.
Take the adjacent-tail difference at a=j−1/2 and j+1/2.
The binomial expansion gives
 a_j=5C j^-6+(7D+35C/4) j^-8+O(j^-9).
The j^-8 contribution of C is 35C/4, from the third derivative
in the symmetric difference; it must be retained when identifying
an individual damping coefficient.

Thus exactly on Re(t)>0 and with continuous real boundary values
 F(t)=5C Li_6(e^-t)+(7D+35C/4)Li_8(e^-t)+G(t)
with G real C^7 on t≥0 by absolute uniform summability of
j^r O(j^-9) for r≤7. Since the fifth and seventh derivatives of
the respective polylogs equal −Li_1(e^-t), their nonanalytic
germs are −t^5 log(1/t)/5! and −t^7 log(1/t)/7!.
Every individual mixed trace is therefore C^4 but not C^5,
with leading nonanalytic coefficient −C/24. The next logarithm
has exact coefficient −(7D+35C/4)/5040, and there is no t^6 log.
Statements about these logarithms are modulo a real C^7 germ;
they do not identify the regular finite constants.

For any two distinct orbits, subtract in the SAME J/4
normalization. Their common Li_6 and their common part of Li_8
cancel exactly. The difference is C^6 but not C^7, with
leading nonanalytic term
 −(D_i−D_j)t^7 log(1/t)/720.
All D values are distinct; there is no accidental cancellation
across any one pair. For example, 1344344331 minus 2334343332
has D difference (96/1225)√π, so its coefficient is
−(2/18375)√π. This sign is consistent with their known positive
modewise difference (its seventh derivative has negative sign).

In original Schwinger normalization the four multipliers are
4 times their differing Gamma factors. The common first collision
log does NOT cancel under ordinary unrescaled subtraction of those
original scalars. Cancellation pertains to normalized carriers
(or to a combination weighted to remove those Gamma factors).
