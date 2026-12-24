# Strict negative angular mean at the pinned K5 quarter boost

The same fixed true shape and k=1 as in the [half-boost proof](../half-boost/README.md) have a strictly negative signed two-angle mean at tau=1/4. The exact normalized interval is `[-2374415243098359844510132,-2374216498357539671274524]/2^96` before the fixed true phase and `[-357277459887099658,-357247554833056332]/2^96` including it. Common positive folded factors are omitted.

The exact real boost radius is bounded by 4004/4751 < .843, giving each normalized Poisson factor <6. If the largest anchor factor M at a vertex exceeds one, the two other factors are <=1/(2M) by the anchor chord identity. Thus each marked or unmarked row product at that site is <=1; if M<=1 this is immediate. The sum of absolute signed marked weights, including betas smaller than one, is bounded by six. For an outer radius in [8/9,9/8], the relative denominator perturbation is at most 843/1256; for an inner radius in [4/5,5/4] it is at most 751/996. These estimates control separate annuli, not simultaneous continuation. The exact alias cap for the directed 384×256 angular grid is the sum of 12(1256/413)^20/((9/8)^384−1) and 12(996/245)^20/((5/4)^256−1). Positive rows are directed before signed pairing; the true phase is independently enclosed from the unchanged side lengths.

Build with `g++ -std=c++17 -O2 quarter.cpp -lgmpxx -lgmp -o check`. The [smoke guard](smoke.log) evaluates no sign. The [full directed evaluation](result.log) returned the displayed strictly negative enclosure.

Moreover throughout tau in [.24,.26] the boost radius is smaller than .846, all Poisson factors are <6, and the absolute tau logarithmic derivative of each Poisson factor is bounded by 2(1+.751²)/[(1−.26²)(1−.751²)]<8. Total power ten and absolute signed sum at most six then give a derivative bound of 480 on the prephase mean. The exact midpoint upper is less than −29×10^-6, so the prephase mean is strictly below −5×10^-6 throughout |tau−1/4|<=1/20000000. Fixed true phase preserves its sign.

No sign claim covers the complement of this narrow band, the whole fixed-shape radial integral, or the full graph.
