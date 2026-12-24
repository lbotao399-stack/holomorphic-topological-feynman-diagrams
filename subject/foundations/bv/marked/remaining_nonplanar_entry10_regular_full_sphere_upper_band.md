# Certified upper full-sphere regular band

Take \(3\le|u|\le8,\ 1/4\le|v|\le3/4\), both full spheres. This is disjoint from the first macroscopic full-sphere band (touching it only at \(|u|=3\)), outside every focal strip or joint-focus box (minimum other-focus distance at least 1/4), and outside the annulus/outer certificates. The whole upper-u band contributes
\[
[4.8539743,\;5.5410922]\,10^{-5}.
\]
The degree-16 prefix enclosure before radial ratio tail is \([4.8918553128,5.5032112431]\,10^{-5}\). Coulomb tail is less than \(3.788093\cdot10^{-7}\), using \(\lambda\le1/4\) and the exact projector monomial absolute majorant with the normalized shape measure. Moment cubature and outward summation account for all remaining width.

Use exactly the previous ordinary radial factorization with \(b=a-1+2y\) on \([3,8]\) and \(b=1-a+2ay\) on \([1/4,3/4]\); the lower and higher angular denominators have checked positive analytic distance margins on every subcell. The degree-16 coupled expansion gives 225046 coefficients and 9309+3085 cached two-variable moments. Use six radial subdivisions in both bands, two y panels for the high radius and eight for the low, and interval tensor Gauss order 22. There are no pointwise K/E evaluations. Cold replay arguments `16 22 u` and about 125 seconds with parallel processes. The earlier exploratory shape/azimuth scan used a wider low-radius interval starting at 1/8, which is not the present domain and is not used as evidence for this certificate.

Adding just this interval to the previous disjoint aggregate gives the positive **partial covered union** \([2.7228690,43.9240949]\,10^{-5}\); this does not bound any remaining compact contribution and does not prove the full graph sign. The radially exchanged upper band requires a separate signed projection and is not taken by symmetry of the amplitude.

## Radially exchanged partner completed

The full-sphere box \(1/4\le|u|\le3/4,\ 3\le|v|\le8\) is independently enclosed in \([2.0130481,2.1185705]\,10^{-5}\), using the same generator with arguments `16 22 v`. Prefix \([2.0190148898,2.1126037262]\,10^{-5}\); absolute multipole tail \(<5.966760\cdot10^{-8}\); cold time about 242 seconds. Addition is valid because the two radial orders have no overlap. The full **swap-symmetric** combined upper band is in \([6.8670224,7.6596627]\,10^{-5}\).

The companion coverage table adds this block once to all previously allocated exterior, annulus, joint focal, separated focal, and first full-sphere regular contributions. Omitting both optional asymmetric diagnostic boxes keeps the covered set and its compact complement swap-symmetric. The covered contribution then lies in \([4.4052503,45.5653325]\,10^{-5}\). Including the disjoint restricted positive diagnostic would tighten the lower bound to \(4.7359174\cdot10^{-5}\) but break that symmetry unless its mirrored box is also allocated. **Neither statement is the whole sign:** a large compact regular complement remains unintegrated.


[Exact rational replay](remaining_nonplanar_entry10_regular_full_sphere_upper_band.py). The two orders were independently cold replayed. [Current disjoint coverage table](remaining_nonplanar_entry10_regular_disjoint_coverage.py) sums only accounted domains, not the unintegrated regular remainder.
