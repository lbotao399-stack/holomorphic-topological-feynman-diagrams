# Exact omitted-strip band: tighter fixed physical terminal charge

Canonical real fixed mixed K5, Schwinger graph 2244343341. Continue
the exact masked archive while changing only the liability on its
actually omitted spare terminal set S^c. All cold CRT, direct rows,
retained-rim and modal ceilings stay unchanged. No full archive re-run
and no subtraction of a physical unknown is used. New fixed upper
<20.12413005878296; prior certified lower is unchanged.

## Polar geometry separating the two Fermi strips

Use archive coordinates f=cos(theta)=sech(v) and sinh|s|=f tan(psi).
At a spare point polar height is r=f/cosh(s); the transverse polar
component is sinh(rho) sin(phi)=sinh(v), where r=sech(rho).
Equivalently these are the ordinary hyperboloid coordinates, with
sinh(rho) cos(phi)=sinh(s)/f and cosh(rho)=cosh(s)/f.
In particular sin²(phi)=(r/f)²(1-f²)/(1-r²).

The omitted psi strip has r<=cot(psi)<=tan(pi/16384) < b=.00019175.
The omitted theta strip has f<=sin(pi/12288)<a=.000255664 and
therefore r<a. For the portion of that strip with r>=b, the above
polar identity gives
  cos²(phi) <= 1-(b/a)²(1-a²) < 4/9.
Both angle guards are exact rational inequalities by
pi<3.141592653589794, sin(t)<=t and tan(t)<=t/(1-t²/2).
The archive missing set is thus contained in the union of r<b
and the disjoint band b<=r<a, |cos(phi)|<=2/3. The second band
is away from both opposite anchors 0 and 3, unlike the full
height annulus formerly charged. The equatorial ideal anchor 5
is still included; its Poisson kernel is integrated exactly, not
bounded pointwise.

## Positive analytic band charge

On this band, from P_a=r/[2(1-sqrt(1-r²)cos(phi-alpha_a))],
P0 P3<=(9/20)r² and P3/P0<=5. With balanced spare weights
(P0 P3)^(5/4)P5 and normalized area (2/pi)r^-2 dr dphi,
use int P5 dphi=pi on the complete circle. The balanced spare
mass per dr on this band is at most
  C sqrt(r),  C=2(9/20)^(5/4).

Retained sites have their previously certified balanced radial
density ceilings 2^(-1/4) each; remaining retained edge bounded
by min(Rx,Ry)/max(Rx,Ry); J<=1. Divide by min(Rx,Ry)<e or not,
with e=.018. On the low region keep both spare transfers <=1.
The retained ordered pair integral over the low height event is
at most e²(log(1/e)+1/2)/sqrt(2), by direct ordered integration.
Thus the low part of the band is at most
  128 sqrt(pi) C (2/3)(a^(3/2)-b^(3/2))
       e²(log(1/e)+1/2)/sqrt(2).

On the high region reuse exact positive bound from the prior
finite spare proof
  Fx Fy <= 2 sqrt(2) r^(3/2) Rx^-2 Ry^-1 (P3/P0)^(3/4).
Its retained weighted pair integral after imposing Rx,Ry>=e
is K_e=[3/(2e)-2+e/2-log(1/e)]/sqrt(2), by splitting the
retained height order. Hence high part at most
  128 sqrt(pi) C 2 sqrt(2) 5^(3/4) K_e (a³-b³)/3.
These two complementary retained cases jointly give the
band charge <.000000443803405614 by directed integer arithmetic.
For r<b the earlier full-J physical spare upper now at
h=b, internal eta=.014,d=.019, gives .000130139970349801 outward.
Adding both directed intervals before decimal rounding gives
the full terminal ceiling .000130583773755414 (the separately
rounded individual printed ceilings can differ by one last digit).

## Exact positive composition and replay

Run python3 ht_mixed_K5_archive_terminal_exact_strip_band_20261221.py
beside the pinned old finite spare integer file. It checks the exact
geometry inequalities and directed bounds, and sums the unchanged
eight prior positive components together with this terminal ceiling:
  1.23926978416218 + .02859991405618950 + .036867173661350
  + .02940040403935940 + .03388437320351078 + .00302209298225
  + .000861444198764 + 18.75209428870560 + .000130583773755414
  = 20.124130058782959094 < 20.12413005878296.
The extra decrease compared with the prior .000256 terminal
geometry ceiling is .000048275854879366, only a comparison
of two valid complete upper bounds.
