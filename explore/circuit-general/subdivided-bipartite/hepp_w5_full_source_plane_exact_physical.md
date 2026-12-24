# Exact physical six-loop amplitude on the two-source plane

For the fixed labelled eight-vertex graph with edges `01,02,03,04,05,12,23,34,45,56,61,07,73` and signed face combination `-Q23+Q34+Q56-Q61`, take the physical source vector `(-3,1+s,-1+t,1,-1-t,1-s,1,1)` in vertex order 0 through 7. The amplitude is exactly linear plus homogeneous cubic in `(s,t)` for this plane. It does not describe all physical sources on this graph or general six-loop graphs. The [binary-cubic proof](hepp_w5_full_binary_cubic_exact_physical.md) explains the cancellation of the nominal quintic terms and the reflection that kills even degree. The diagonal linear coefficient was already fixed by the exact independent eight-vertex evaluation and the known diagonal cubic. What was missing was the orthogonal linear coefficient.

In the orthogonal linear archive, the ear variable has degree at most three. Simpson weights `(1,4,1)/6` at `(0,1/2,1)` integrate it exactly; the midpoint alone does not. The signed W4 term is fixed by two independently sampled exact source calculations. The remaining W5 term uses exact pole/Taylor and modal data, checks withheld modes, and evaluates the rational wheel sum two ways. The resulting exact coefficients and checks are below.

## Independent arithmetic certificate

The immutable full-ear-Simpson W5 orthogonal-linear archive has SHA-256 d80fc622a3e8e84a41ad43fa3f002d835c8184aee5ff0afbe853fc08603094ea. From only its compact by-node receipts, all 15 exact first pole derivatives, projector data, and the exact independent double-endpoint Taylor slot, the polynomial CRT/Lagrange reconstruction used 22 modes and verified both separately measured exact holdouts n=22,23. The confluent rank is 54 with determinant 34322 modulo 65537. The unscaled numerator SHA-256 is b6f997faa7f2eda263d097bcab8c5526164dc0948570687879b05d34eff43306. Independent summation in n using shift/inverse-binomial convolution agreed with the y-coordinate wheel sum.

The raw W5 vector in pi^3 times (1,zeta(2),zeta(4),zeta(6)) was (-13980403/2806650,4871683/12474000,194781/49280,0); its physical W5 scale is 5/4. The independent W4 marked replay and the original W4 linear log agree on (-79027/127575,2495/36288) in (pi^3,pi^5). W4 is not multiplied by 5/4. Their full physical orthogonal linear vector is (-2846533/415800,8988433/59875200,64927/1182720) in (pi^3,pi^5,pi^7).

In original U/V plane coordinates (s,t), the independently combined physical K(s,t) vectors in (pi^3,pi^5,pi^7) are:
- s: (-25061117/5613300,379021/2993760,58717/1774080)
- t: (26734157/11226600,-1408013/59875200,-77347/3548160)
- s^3: (4336/10395,-2549/138600,-179/73920)
- s^2*t: (-18383/5775,632/14175,3329/118272)
- s*t^2: (5353451/1403325,-474137/1871100,-4019/295680)
- t^3: (-70243/42525,29263/415800,811/84480)

Both mixed cubic vectors match the prior independent D/O-to-U/V table. Exact substitution reproduces the known diagonal and orthogonal cubic coefficients, the measured independent orthogonal linear coefficient, and the independently verified original eight-vertex value at (s,t)=(1,1).

The exact physical linear ratio L(O)/L(D) lies in [-0.487094774630,-0.487094774629]. It is strictly between the critical-regime thresholds (-0.735324,-0.735323) and (1.726421,1.726422), so the full physical plane has four nondegenerate Morse critical points at four distinct nonzero levels. The unique cubic-null slope alpha lies between -0.378095 and -0.378094; L(1,alpha)<0, so the admissible rays approach it from smaller t/s. The zero-level curve is smooth, connected, and asymptotic to that one line. These are interval-certified deductions from the complete physical coefficients, not from the discarded midpoint source.

