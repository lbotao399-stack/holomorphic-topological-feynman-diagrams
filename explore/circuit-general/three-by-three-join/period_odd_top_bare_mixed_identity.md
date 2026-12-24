# The odd-star highest ray is a bare mixed period

Use the fixed-letter notation and normalization of the [ordinary logarithm quotient](period_ordinary_log_depth_quotient_theorem.md). For odd N≥3 the top-ray master previously written
```
E_N = A_{N−1}[X²/2−Y²]
```
equals exactly
```
E_N = 2 M_N[1]/(3N).
```
Indeed inversion gives A_{N−1}[XY]=A_{N−1}[X²]/2. Apply the ordinary integration-by-parts identity with n=N−1 and H=Y:
```
A_{N−1}[Y²] = M_{N−1}[XY] − M_N[1]/N.
```
For the even F degree, the fixed-letter S3 identity gives M_{N−1}[XY]=A_{N−1}[3XY−Y²]/2. Solve this two-term relation. There are no diagonal or boundary remainder terms. It is an equality of actual integrals with the stated 1/π measure.

There is also a pointwise-sign expression. Conjugation is odd on F^N and sends M to its complex conjugate, so
```
M_N[1] = (1/2) ∫ F^N (z−b)/(A B) d²z/π.
```
Here M−conjugate(M)=(z−b)/(A B). The ratio F/(z−b) is the strictly positive q2 unit triangle (with the same normalized position measure). Thus the displayed integrand has constant sign (−1)^((N+1)/2) off the diagonal and is not identically zero. This simplifies the earlier Gram-positivity proof for E_N without altering its normalization or arithmetic. It also gives a directly independent ordinary Fourier representation using bare mixed cells rather than two same-pole quadratic cells.

