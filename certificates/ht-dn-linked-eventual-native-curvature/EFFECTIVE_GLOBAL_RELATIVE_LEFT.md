# Relative left proof and effective global splice at λ≥10^28

Scope: positive fixed-source linked DN ratio. This reduces the previous huge threshold by keeping the complex e^(-z) factor *relative*. No signed checker or empirical estimate. The previous effective moving-left guard t≥10000,tX≥512 and entire effective right-half theorem X≥1/2 at λ≥10^28 are assumed as independently derived shared proofs, not numerically inferred.

Let L=λ/2≥5·10^27; define origin-normalized exact rλ(z)=Σ u_jρ_j(z/L)/Σ u_jρ_j(0), u_j=λ^(2j)/(2j)!, and φ(z)=e^-z(1+2z). For every disk |z−x0|≤1/4, 0≤x0≤512, we show |rλ/φ−1|<3·10^-8.

## Native relative error on the disks

Let j∈[L/2,2L], w=jz/L, s=|w|≤1026, B=1+s, κ=w/(2j−w). The exact normalized Laplace expression is
  ρ_j(w/j)/ρ_j(0)=(1−w/j)^(j+2)(1+κ)^2 [a0 L4+a1 L3+a2 L2]/[L4(0)+2L3(0)].
The zero-tilt law gives s_L=2√(A B_gamma), A~Gamma(j+(m+1)/2), B_gamma~Gamma(m/2), independently. For β=|κ|≤s/j, Young 2β s_L≤A/(j+1)+4β²(j+1)B_gamma gives E exp(2βs_L)≤e^5 and E[s_L²]≤28j. Therefore |L_m(κ)/L_m(0)−1|≤100s/√j<1/100. The exact zero-tilt Gamma ratios give L3(0)/L4(0)≤2/√j, L2(0)/L4(0)≤2/j. This is the same independently checked analytic bound as the huge-source checkpoint, retaining s rather than a fixed large disk in the prefactor.

Direct polynomial bounds here are |a0−(1+2w)|≤40B²/j≤B/√j, |a0|≤3B, |a1|≤12B and |a2|≤10B. For a1, bound (2N+1)|κ|≤5s and 4N|κ|²≤s, and |1−κ|≤2. For a2 use 2N|κ|²≤10s²/j. These and the Gamma bounds show the numerator normalized by L4(0) differs from 1+2w by ≤(89+300s) B/√j≤300 B²/√j. Dividing by 1+2L3(0)/L4(0) loses at most another 8B/√j. Let E=(j+2)log(1−w/j)+w with branch at zero. The elementary logarithm remainder gives |E|≤8B²/j. Thus |(1+κ)^2 exp(E)|≤101/100 and its difference from 1 is ≤12B²/j; the latter times |1+2w|≤2B contributes ≤B²/√j because √j≫24B. In particular
  |ρ_j(w/j)/ρ_j(0) − exp(−w)(1+2w)| ≤ 400 B² |exp(−w)|/√j.
Keeping exp(−w) in this bound is the main improvement over the previous absolute argument.

## Linked large-source weighting near the real disk centers

ν is the Poisson(2L) law conditioned on even N=2j. Let π be its native origin weight tilt by ρ_j(0). The independently established bounds (j+1)^(-3/2)/20≤ρ_j(0)≤40(j+1)^(-3/2), ν(bad)≤4exp(−L/4), and ν-centered E[(j−L)^2]≤L imply A=Eνρ_j(0)≥1/(240L^(3/2)) and dπ/dν≤30000 on good j∈[L/2,2L]. Put δ=1−j/L, x=Re z, and E_good for the unnormalized good expectation under π. Then E_good δ²≤30000/L. The even-Poisson mgf is exact:
 Eν exp(s δ) = e^s cosh(λ exp(−s/λ))/cosh λ.
For |s|≤2052 this is <2, since λ≥10^28, e^v−1−v≤v² at |v|≤1/100, and the cosh ratio differs from the corresponding exponential by at most 1+exp(−2λ exp(−s/λ)). In particular E_good exp(4xδ)≤60000. Using |e^v−1|≤|v|max(1,e^v) for real v gives
 E_good exp(2xδ) ≤1+2|x|√(30000/L)√(1+60000)<1.001.
It follows that E_good exp(xδ)<1.001, and E_good[|δ|max(1,exp(xδ))]≤1.5√(30000/L).

On a disk centered x0, |1+2z|≥1/2+2x0 and B≤3/2+2x0, hence B/|1+2z|≤3. Divide the native relative mode error by |φ(z)| and sum good j. Its expectation is ≤1200·1027/√(L/2) times E_good exp(xδ), which is <2.5·10^-8. The replacement of φ(w) by φ(z) is controlled by
 φ(w)/φ(z)=exp(zδ)[1−(2z/(1+2z))δ], with |2z/(1+2z)|≤3.
Straight-line integration for exp(zδ)−1 and the preceding good bound give < (513+3)·1.5√(30000/L)<2·10^-9. Bad modes are negligible: ambient positive Bernstein and mass ≤1 give |ρ_j(z/L)|≤(2j+4)exp((4j+6)·513/L). Cauchy–Schwarz with the same ν Chernoff event and exact mgf bounds gives native bad sum after dividing by A at most 7200 L^(5/2) exp(8·513+6−L/8). Dividing by |φ(z)|≥(1/2)exp(−513) still gives <10^-10 for L≥5·10^27: use exp(L/16)≥(L/16)^3/6 on one half of exp(−L/8), and the remaining exponent is <−100. The omitted π mass times the target contributes <10^-10 by its even simpler exponential tail. Thus the asserted <3·10^-8 relative disk bound follows.

## Exact derivatives, sign and splice

Set E=rλ/φ−1. Radius 1/4 Cauchy on each centered disk gives |E′|≤1.2·10^-7 and |E″|≤9.6·10^-7 on the real [0,512]. Therefore |log(1+E)′|<1.21·10^-7 and |log(1+E)″|<9.7·10^-7 (differentiate quotient exactly and use |E|<3·10^-8). Native m=Xρ has log-z slope 1+z(log rλ)′ and curvature z(log rλ)′+z²(log rλ)″. Its slope differs by <0.001 and curvature by <0.26 from the limit. The limiting slope is ≥2/3 on [0,1], hence V>0 there; the limiting curvature is ≤−7/9 on [1,512], hence C<0 there. This gives the strict conditional sign on the entire bounded left band.

For X≤1/2 beyond z=λX/2=512, one has t=λ√(1−X)≥10000 and tX≥1024/√2>512, exactly overlapping the effective moving-left guard. For X≥1/2 use the independently certified effective right-half λ≥10^28. The q endpoints and Δ strictness and the independently audited integrating factor and actual confluent TP3 give exactly one simple maximum for the positive fixed-source physical ratio whenever λ≥10^28. This does not resolve the finite compact-to-eventual gap or the signed carrier. The improvement comes from solving the left constants relative to φ, not from lowering the right-moving t threshold.
The source comparison is closed by [the effective moving-left proof](EFFECTIVE_MOVING_LEFT.md) and [the effective right-half estimate](EFFECTIVE_RIGHT_HALF.md). All derivatives on the bounded left disk are relative to the strict positive real reference rather than to its small absolute size near the overlap. The qualitative and larger-threshold proofs remain valid but are superseded by this sufficient eventual bound.
