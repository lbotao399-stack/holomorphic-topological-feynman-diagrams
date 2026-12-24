# Stable Mellin reconstruction from non-Gaussian top-hat scans

Keep the original exterior tent normalization of DD_ORIGINAL_TENTS_POSITIVE_OLD1_MARKER_OPERATOR.md. This theorem applies to any signed folded ratio density f for which e^{t/2} f(e^t) is L², provided the physical resolved ratio representation holds. In particular finite absolute ratio mass, locally bounded density (including at the pin) and an O(w^−3) far tail suffice if f is bounded also on compact interior ratio intervals. The statement is a continuum inversion, not stability from finitely many scans or scalar pointwise error. It does not presume any sign.

Use the physical nonnegative top-hat marker 1_{|u|≤As} and measure its response B(s). For a=1/2 and t=log s, let F(t)=e^{at}f(e^t), U(t)=e^{at}T(e^t) where T(s)=∫_s^∞f(w)dw/w, Q(t)=e^{at}P(e^t), and V(t)=e^{(a−1)t}B(e^t). Here P(s)=∫₀^{1/2}(3−4v)T(s/v)dv is the exact original exterior tent layer cake; the physical even density is P(|u|/A)/(4A). In particular B(s)=(1/2)∫₀^s P(x)dx. All the underlying weighted log transforms are bounded convolution operators on L² by exponentially integrable kernels; thus the identities can be proved first for smooth compactly supported F and extended in L².

With Fourier transform using exp(−iωt), exact multipliers are:
   Û=F̂/(a−iω),
   Q̂=2^(−a+iω) (a+4−iω) Û/[2(a+1−iω)(a+2−iω)],
   V̂=Q̂/[2(1−a+iω)].
For the first, write U(t)=∫₀∞e^(−ar)F(t+r)dr. For the second, Q(t)=∫₀^{1/2}(3−4v)v^a U(t−log v)dv and evaluate its elementary factor. For the third, change variables x=e^{t−r} to get V(t)=(1/2)∫₀∞e^{−(1−a)r}Q(t−r)dr. No circular step uses recovered f or absolute data from another marker family.

Write m(ω) for the total multiplier F̂→V̂. The sharp constants are
   [1/(4√2)]∥F∥₂ ≤ ∥V∥_{H³} ≤ [6/(5√2)]∥F∥₂.
For a=1/2, let x=4ω². Then 32(1+ω²)^3|m|²=N(x)/D(x) with N=(x+81)(x+4)^3 and D=(x+1)^2(x+9)(x+25). In ascending coefficient order N−D=(4959,3468,726,57,0) and 576D−25N=(0,179984,143844,18411,551). Hence 1≤N/D≤576/25 for x≥0, with the lower infimum at infinity and upper maximum at zero; Plancherel and Fourier-band localization show both constants sharp.
The norm is Bessel-potential H³ and Fourier transform unitary. The inversion is explicit: divide V̂ by m, then multiply the inverse Fourier transform by e^(−t/2). It works for signed f without anchor charts, and B need not vanish at infinity because its weighted registration does. The direct point-physical density scan Q instead loses only two derivatives.

The three-derivative loss for B is necessary in ordinary Sobolev norms on log width, already for smooth real signed densities compactly supported in one fixed annulus. Pick a nonzero smooth compactly supported φ(t) and F_n(t)=φ(t)cos(nt). Its L² norm tends to ∥φ∥₂/√2. For any 0≤r<3 the H^r norm of the associated V_n tends to zero: the spectrum consists of two translated copies of Schwartz φ̂, and the weight (1+ω²)^{(r−3)/2} tends pointwise to zero after each translation and is bounded by one. Thus an L² inverse with a weaker (H^r, r<3) observation norm is impossible for this class. This is not a claim that arbitrary such trial f are achieved by varying the physical Feynman boundary label; it concerns the original exterior marker transform acting on its input ratio density.