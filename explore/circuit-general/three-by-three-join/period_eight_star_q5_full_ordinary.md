# Complete ordinary evaluation of the individual strict q5 eight-star scalar graph

Use the actual strict K3,8 graph specified in period_eight_star_top_ordinary_weight17.md: eight leaf triples (1,1,4), two moving-hub unit edges, and no anchor-anchor edge. The projection, gamma factors, normalization and strict cuts are unchanged. No linear combination with other graphs is needed.

The finite plane integration-by-parts replay expresses its scalar as one rational term, seven diagonal universal constants and ordinary simple-pole cells. In order (P64, B11, B20, B101, B120, B21, B30), the universal coefficients are:
```
 2430579456164768444690718674817322392577/863922650154371466240975224832000000000
 1483651804070559707791164989138996852707/1923733216362684886910680665415680000000
 1996597609461179604711080045608888236394979/18936933806140187922055822353156605952000000
 -3154436555010599497353070299287/82637229315347745087329280000000
 -54123717603179107317739/2555872279898050713600000
 -17858771531996632943729/1865748126800559665664000
 -693417203/3598041807360.
```
The B21 and B30 evaluations are independently pinned in period_universal_weight14_ordinary.md and period_universal_weight16_ordinary.md. The simple-pole inputs are in period_eight_star_cells_g5.py and are reduced by the ordinary Fourier theorem. Combining these data in period_eight_star_q5_full_ordinary_replay.py gives 7,162 ordinary words for the residual (SHA-256 d21005e24d5e872ccbb1017a23f112c88a83b88a1f895c8d46178e058935eac8) and 160 nonzero exact coefficients for the full scalar (SHA-256 a27e7fae87424ac7fce6621ca0a73e4165a129f273cc8ef443ef10d959671cac). That complete coefficient vector is also embedded in the separate interval checker.

Exact rational Hölder propagation gives
```
 3.0598846336568098260072851428252049792e-7
   < G <
 3.0598846336568098260072851441048524952e-7.
```
The independent direct positive position-space quadrature gave approximately 3.05988463365681e-7. The interval replay is period_eight_star_q5_full_ordinary_Holder_interval.py.

Its homogeneous top part is A_0[F^8]/40320. The exact ordinary coordinate rank distinguishes this part from all products of strictly lower positive weights and from ζ(17). Numerical interpretation as new relative to the lower-weight ordinary period field and all single odd zetas uses the external verified Hoffman independence theorem and the graded polynomial algebra; positivity, exact value, and the coordinate rank do not need this numerical interpretation.

