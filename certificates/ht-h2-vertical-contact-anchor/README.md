# Directed anchor enclosure of the common vertical contact correction

For the explicit local vertical-slit branch prescription at A=1, E=1/2, the common one-edge contact correction is strictly positive in both real and imaginary components. This correction is relative to the spherical-coordinate iterated zero-detuning finite part. It is not the total lateral value or an identification of a physical contour.

The exact 8192-cell enclosure uses denominator
```
D = 1208925819614629174706176 = 2^80,
```
and gives
```
Re C in [742766990061251254877,1295060801677452961792]/D,
Im C in [829913959956240548588,1384958077746666550164]/D.
```
A prior 1024-cell enclosure included zero in both components and is retained separately. The successful refinement used the unchanged checker on the same exact packet and no approximate signs.

## Replay from the canonical signed numerator table

Place the expanded canonical signed-row TSV beside the two standalone scripts (or pass its path). The input hash is for the expanded ASCII rows, not for a compressed archive. Python with SymPy is required only for the exact compiler; the directed integration checker uses Python's standard library.

```sh
python ht-h2-contact-anchor-compiler.py ht-h2-full-T-edge-signed-rows-2026-12-22.tsv > ht-h2-contact-anchor-packet-v2.json
python ht-h2-contact-anchor-directed.py ht-h2-contact-anchor-packet-v2.json 1024 > ht-h2-contact-anchor-directed-1024.json
python ht-h2-contact-anchor-directed.py ht-h2-contact-anchor-packet-v2.json 8192 > ht-h2-contact-anchor-directed-8192.json
sha256sum ht-h2-full-T-edge-signed-rows-2026-12-22.tsv \
  ht-h2-contact-anchor-compiler.py ht-h2-contact-anchor-directed.py \
  ht-h2-contact-anchor-packet-v2.json \
  ht-h2-contact-anchor-directed-1024.json ht-h2-contact-anchor-directed-8192.json
```

Expected SHA-256:
```
9b59041716ee799325247f7e348585701ac9048d8d49357ddce509d3879bab75  ht-h2-full-T-edge-signed-rows-2026-12-22.tsv
67226d47a99d7b8d58ac188a812f289baad69aac84a55c2c781eb9f334ce5675  ht-h2-contact-anchor-compiler.py
27ab2838c2b83bf1784de37ff2ddecc92abb88fbd91408d120e1691585ed1ddb  ht-h2-contact-anchor-directed.py
88fa23e3a7b1ed79c2473fe654c2c3f868749552e98a4922ae66eb69260b3136  ht-h2-contact-anchor-packet-v2.json
667cf0544ed66304a4a8dbb381f5c5b0bf1e77b9ef80d11a6144e6c1d6684ff5  ht-h2-contact-anchor-directed-1024.json
5554e5004e4571a43fb21025ed51918507c6e1886112b5a1801750b774b07f77  ht-h2-contact-anchor-directed-8192.json
```
Original successful process receipts report elapsed 4.752 s (compiler), 2.534 s (1024), 20.472 s (8192); timing is not an output invariant. The deterministic JSON files retain numerators for each complex channel and the separately bounded Euler master. The directed checker integrates full-cell interval enclosures, rather than using the numerical difference of the two runs as an error estimate.

## Intrinsic normalization for this one-edge comparison

For rho=x+z, q=x/rho and h=(y-t)/rho, the absolute volume Jacobian is rho². The full angular quadratic coefficient is
```
J = [F/(U_1^(15/2) W^(15/2))] dq dh
```
in the projective chart. It is not the individual joint radial pole, which carries a one-half factor under the symmetric r^(2 lambda) regulator. The contact coefficient is the pairing of the full J with log(omega_x+omega_z); the checker integrates in q and includes the longitudinal primitive and contour factor, with no extra factor from dq=ds/2. Complement reflection, if taking a paired equal-test sum, is a separate factor of two and is not included in these intervals.

The difference of a horizontal cutoff and an ordinary spherical cutoff yields the logarithmic pairing of the compatible angular density. Compatible angular partitions produce the same coefficient because they sum to the same weighted density before continuation. Varying the smooth shape of either exhaustion with its normalization fixed gives the same logarithm identity. The value is nonetheless a correction relative to a specified radial finite-part convention: a positive change of radial defining function can transfer an angular logarithmic functional between the iterated finite part and the contact correction, with no change in their sum for the same continued pairing. An independent slit reset is not such a scheme change. No claim is made about a physical Gaussian continuation or an alternative contour.

An independent exact compiler replay and independent 8192-cell integration replay reproduced the canonical output byte for byte.
