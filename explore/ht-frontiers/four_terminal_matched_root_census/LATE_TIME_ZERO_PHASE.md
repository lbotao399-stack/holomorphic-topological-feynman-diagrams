# Exact t=1 zero-phase threshold, physical motion, and public replay pins
At t=1 and b>1 the sole-root branch below the earlier b_C threshold crosses phase zero exactly once, at b_Z∈(1.22698542421,1.22698542422). Its local physical continuation b_Z(t) is analytic and b_Z′(1)∈[−6.459973867,−6.459731929]. Thus near t=1 from below the crossing lies slightly above its limiting ratio, and moves toward smaller b as t increases. This threshold is distinct from b_C≈1.53320, where the unique root reaches negative infinity.

## Exact finite-zero equation and branch sign
Use the t=1 exact density-Laplace identity and D′ from [the monotone-density theorem](LATE_TIME_DENSITY_THRESHOLD.md). Integration in x gives
G_phys(0)=D(0)+∫₀¹(1−x)D′(x)dx
=b(b+1)I0_p/24 · [(2q−1)m+q m2−1],
since L=L0(1−qx), L0=2b/(b−1), and (1−x)D′ proportional to −x L/√p. Here q=(1+1/b)/2, m,m2 are the first and second x moments of the normalized elliptic weight, I0_p>0. Integrating the derivative of sqrt[x(1−x)(1−qx)] (zero at both faces) yields 3q m2=2(1+q)m−1. Hence
G_phys(0)=b(b+1)I0_p/72 · [(8q−1)m(q)−4].
The bracket strictly increases in q because m(q)>0,m′>0, from <0 at q=1/2 to >0 as q→1, giving exactly one q_Z and b_Z. At q_C where 2q m=1, its value is −1/(2q_C)<0, so q_Z>q_C, i.e. b_Z<b_C. The already proved sole phase root changes sign across its crossing from positive amplitude on the earlier phase side to negative on the later side. Thus it lies at positive ξ for b<b_Z, at 0 for b=b_Z, at negative ξ for b_Z<b<b_C, and there is no finite root at/above b_C. Exact directed Wallis500 bounds at b=1.22698542421 and b=1.22698542422 give bracket [7,8]·10^-12 and [−22,−21]·10^-12.

The pinned angular H(0) is analytic near (t,b)=(1,b_Z), and its strictly negative b derivative at its zero follows already from q_b<0 and the exact monotonic bracket with positive prefactor. The near-boundary physical zero locus b_Z(t) exists uniquely by IFT. A separate exact derivative check differentiates the pinned U0 integral in k,z and yields, uniformly over the certified b_Z box at k=1/2, H_k∈[−633249943,−633247549]·10^-9 and H_z∈[36894634,36895878]·10^-9. Here k_t=1/4 and z_b=−1/b², and any positive gauge derivative multiplies the zero and drops out. Therefore b_Z′(1)=b² H_k/(4H_z) has the stated strict interval. The checker uses (1−q x)^−5/2 angular expansion with coefficients (2j+3)(2j+1)μ_j/3, exact arcsine moments, monomial rectangle bounds and a geometric ratio 0.92 for the positive omitted envelope; no numerical sign is used.

For sufficiently late t<1 and uniformly on any fixed range b≥b_min>1, the previously proved actual near-boundary census yields the same sign labeling with b_Z(t),b_C(t) wherever those ratios lie in range. Compact H(0) sign persists away from b_Z and the local slope stays negative at its continuation; exterior ranges have no root; b_C has its separate negative-tail classification. This does NOT claim no other zero-phase crossings in a simultaneous b↓1 limit outside every fixed b_min: the distinct joint-corner theorem already shows another kind of threshold there.


## Exact replay

Use the [immutable scaled angular coefficients](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/c3bc9761359b736c4e93f2a3f1509096dec08d74/certificates/ht-four-terminal-global-to-seven-tenths/inputs/scaled_u.json) and run `python check_late_time_zero_phase.py scaled_u.json`. The input SHA-256 is `c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413`.
