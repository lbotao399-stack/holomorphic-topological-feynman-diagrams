# Three calibrated theta probe families separate two broad profiles

Use the fixed physical rank-six theta graph from SIMPLE_RANK6_TWO_BROAD_THETA_SHARP_PROBE.md, with the same named old core, scoped annular shared marker and known scaled narrow Gaussian, unit quotient source, and **hol-passive** exterior sites u and v. Keep all physical labels and sources fixed. The old conditional weight O(x/L_A) is known and of one strict sign on the marker annulus, and all observations below are actual normalized inward lower-chain amplitudes after joint cutoff removal.

Suppose two unknown even bounded continuous profiles h,g are present simultaneously at u,v. Three calibrated observation **types**, each as a function of the continuous anchor A>0, suffice to determine both profiles up to their separate additive constants. These are not three scalar samples. The construction assumes permission to mix a profile with a known calibrated profile at its own vertex. With no such control, even infinitely many anchor/width observations on the original two passive-unknown setup have the explicit reciprocal-affine non-uniqueness below.

## Three actual measurement types

Write `K_A(h,g)` for the measured theta amplitude. It is bilinear in these two profile factors, since every finite cutoff Gaussian integral is linear separately and the cutoff-removed limits exist absolutely. Choose known calibrated even profiles (p_A(x),q_A(x)=\max(1-|x|/A,0)) for the two respective slots (using the same tent in both is fine). Measure
$$
 Y_0(A)=K_A(h,g),\quad
 Y_1(A)=K_A(h,(g+p_A)/2),\quad
 Y_2(A)=K_A((h+q_A)/2,g).
$$
If the unknowns take values in [0,1], all mixed profiles do as well. The linear combinations (2Y_1-Y_0=K_A(h,p_A)) and (2Y_2-Y_0=K_A(q_A,g)) recover the two single-profile channels without requiring h or g to be known first. The graph and hol sources are identical across all three experiments.

For either channel, the theta front-edge singleton provides a nonzero h(A) or g(A) atom and the other singleton terms provide a finite absolutely continuous log kernel. The earlier same-image pair wedge zero, the common D chord sign, and passive erfc strict sign for the known tent are what make each atom genuinely nonzero. Equally absolutely continuous remainders cannot subtract that point atom. Normalization by the known atom coefficient, or calibration with bounded bumps narrowing to ±A, yields high-frequency conditioning of each isolated source; the linear differences have a fixed coefficient norm and introduce no frequency-dependent amplification.

## Why isolated Mellin zeros do not obstruct exact recovery

In either single-profile channel let K denote the calibrated log kernel, an atom at zero plus an L¹ density. Its Fourier multiplier tends to its nonzero atom coefficient at high frequencies. It is holomorphic on (|\operatorname{Im} z|<1), because the absolutely continuous part has absolute moments in the multiplicative profile coordinate w of orders +p and −p for each 0<p<1. Here is an independent check of this last fact, including the passive (not point-evaluated) unknown slot.

Set A=1 by common scaling and restrict x to the compact shared annulus. For a still uncollapsed passive profile, its quotient density on w is proportional to (\partial_w\operatorname{erfc}(D_\tau(w)/\sqrt{s})). Its absolute integral is ≤2. Because (D_\tau(w)\ge1-|x|\ge1-\rho>0) and \(|D_\tau'|\le2\), its pointwise magnitude on |w|≤1 is uniformly bounded in s by maximizing (s^{-1/2}\exp[-(1-\rho)^2/s]). Thus the negative p moment is uniformly finite for p<1. Outside the interval between endpoints the distance is (D_\tau=|1-\tau x|+2\operatorname{dist}(w,[\tau x,1])), so positive p moments are bounded by C_p(1+s^{p/2}) after a one-dimensional Gaussian estimate.

At fixed pair q,w_0, put e=q²/(1−x)², f=w_0²/(1+x)², c=1/s. The normalized angular quotient envelope from the sharp theta proof reduces the extra positive moment to
$$
 ef\int_0^\infty (e+f+c)^{-3}c^{-p/2}dc
 =ef(e+f)^{-2-p/2}B(1-p/2,2+p/2)
 \le\tfrac14(e+f)^{-p/2}B(1-p/2,2+p/2).
$$
The remaining q,w_0 Gaussian integrates this for p<2, since e+f bounds (q²+w_0²)/(1+ρ)² below, and the radial density in two real coordinates is proportional to radius. The other known real factors and x interval are bounded. Point-evaluated h(x) in the other singleton term has x in the annulus and therefore all moments. This proves the common strip claimed above; the full high-frequency limit being nonzero rules out an identically-zero symbol, so any real zeros are isolated.

In the log coordinate physically admissible profiles are bounded continuous and have a finite limit at minus infinity. The distributional Fourier uniqueness argument from SIMPLE_RANK4_RANK5_JOINT_PROFILE_SEPARATION.md now applies without any new assumption on real zeros: localize Fourier support near an isolated real zero. The inverse localized transform is a bounded exponential polynomial with a limit at minus infinity; away from frequency zero that limit is zero and forces the term to vanish. Only an additive constant is left. Constants really are invisible (next section). Thus exact inverse modulo constants, and stable inversion above all sufficiently high frequencies, hold for both recovered single-profile channels. No uniform inverse at low frequency or a finite scalar-sample inverse is asserted.

## Explicit blind non-uniqueness even with both values normalized at zero

With passive hol sources at u,v, a constant profile at either slot annihilates the **full** theta amplitude: its own singleton pair cancels between h(A),h(x), while in each other's singleton it is the still-passive ear and has zero split integral. This cancellation is an exact wedge/erfc identity, not a baseline calibration assumption. Consequently for any real a>0 and all anchor/width/marker choices in the scope,
$$
 K_A(1+a(h-1),\,1+a^{-1}(g-1))=K_A(h,g).
$$
This produces genuinely different physical pairs even when both profiles are normalized to be one at zero and constrained between zero and one. For example choose (h=1-(1-e^{-|x|})/4, g=1-(1-e^{-2|x|})/4) and a=2; all four resulting functions are even continuous, satisfy the stated bounds and normalization, and the old and new pairs are neither equal nor merely exchanged. They give identical blind data for every admissible width. Hence profile mixing or another known independent terminal input is essential to absolute separation in this observation class. The passive-source hypothesis is essential to the additive constant cancellation, although plain reciprocal multiplicative scaling follows from bilinearity alone.

Replay check_two_broad_calibrated_probe_separation.py checks the bilinear extraction, normalized blind gauge and shifted beta normalization using exact arithmetic. It is not a numerical approximation to the signed graph kernel.
