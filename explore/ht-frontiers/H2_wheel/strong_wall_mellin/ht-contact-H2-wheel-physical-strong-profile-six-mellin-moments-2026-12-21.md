# Six exact integral Mellin moments of the strong wheel wall

For the same physical normalized wheel, kappa(a)=lim_{b→∞} b² H(a,b)=a L(a)/(8(1+a)^6), where L(a) is the [exact cubic ray fibre coefficient](ht-contact-H2-wheel-complete-split-one-large-rate-surviving-shape-elementary-channel-2026-12-21.md). Its profile Mellin integral ∫ a^w kappa(a) da converges absolutely for −5/2<Re w<7/2, by the exact endpoint behaviors of the strong ray L. For all integer values in this strip, divide the integral by pi² to get:

| w | rational part | coefficient of log 2 |
|---:|---:|---:|
| −2 | 12379/1819125 | −256/24255 |
| −1 | −923/606375 | 256/121275 |
| 0 | 1933/67375 | −5024/121275 |
| 1 | −204661/1819125 | 1312/8085 |
| 2 | 507611/1819125 | −6976/17325 |
| 3 | −1015841/1819125 | 3904/4851 |

All values are strictly negative. The middle w=0 independently reproduces the already archived integrated strong tail. The w=−2 and w=1 moments occur as additive vertex residues of the physical two-variable Mellin convergence pentagon.

## Exact finite-interval integration

Use s=sqrt(a) and the known closed L:
    L=256pi/1819125 [R+(P+J)atan(s)−pi P/2],
    P=2355s^8+4905s^6+2865s^4+315s²,
    J=120(1+s^(−2)),
    R=2355s^7+4120s^5+1701s³−160s−120/s.
The measure factor after removing 32pi/1819125 is p(s)=2s^(2w+3)/(1+s²)^6. Work throughout between two common finite bounds. The rational antiderivative A of p(P+J) becomes ordinary rational partial fractions in t=s², so A=A_0+ell_0 log(s)+ell_1 log(1+s²), with A_0 rational in s². Integrating A' atan(s) by parts leaves the exact rational primitives of p R−A_0/(1+s²) and −pP/2. Their separated growth at zero or infinity must not be discarded: combine both primitives with A atan(s) and take the endpoints of this combined expression, as done and derivative-checked in the replay. The remaining integrable log contributions are ∫ log(s)/(1+s²)=0 by inversion, and ∫ log(1+s²)/(1+s²)=pi log 2, by s=tan t and the elementary doubled-angle integral of log cos t. This yields the table without inferential fitting. Exact directed log bounds are also checked. The replay takes the already independently verified strong ray formula as input, not a fresh build of its graph contraction.

[Independent finite-interval integer moment replay](ht-contact-H2-wheel-physical-strong-profile-six-mellin-moments-2026-12-21-replay.py).
