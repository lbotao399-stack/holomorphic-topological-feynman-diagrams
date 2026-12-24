# Noncancellation of the actual unsubtracted second coefficient

On the stated transverse surface a=u+i, T=−iε(1+u²), use the already verified fixed-ε symmetric transverse Hadamard prescription and the same-point ordinary angular endpoint background. The analytic matched theorem identifies the second weighted coefficient as L₀(u)[F_end(a)+B(a)]. At u=0 the two normalizations are exactly
F_end(i)=(2π/1287) ∫H,   B(i)=π²(109+181i)/40320,
where H is the complete signed K=0 endpoint density with angular J00 removed, and the integral is over the physical split cube. We now exclude cancellation without assuming an endpoint phase.

Three independent signed-source absolute certificates cover disjoint interiors of the full cube (boundaries overlap only on measure-zero sets). All include the exact reflection factor and coordinate Jacobians as in the global chart construction:
- Lower normal core r≤1/2: ≤1.43370313 (all four sectors, exact Bernstein grid).
- Lower off-core r≥1/2: ≤6.674601046019 (all four sectors including physical rims, 600 priority bisections and 2648 final leaves, exact upward step weights).
- Whole upper y≥2m: ≤1.39863255 (including both weighted singular rim cells).
Therefore ∫|H|≤9.506936726019. These are certified composite bounds, not quadrature estimates or fitted values. They do not prove the stronger unused ∫|H|<5 target.

On the other hand ||B(i)||/(2π/1287)=1287π sqrt(44642)/80640 >4737161/448000>10.5, using π>157/50 and sqrt(44642)>211. Thus the strict triangle lower bound is
||F_end(i)+B(i)|| > (2π/1287)(7469583542867/7000000000000).
More precisely the fixed unit direction parallel to B(i) gives at least the same component lower bound. After multiplication by L₀(0), this yields a strictly positive component in the direction of L₀(0)B(i), with scale multiplied by |L₀(0)|. It is essential not to label this as the plain real part, which is not what the norm comparison proves.

For the extension of the center result, the endpoint is continuous at a=i on the local transverse parameter line: the same previously proved endpoint order-ten numerator and uniform proper-axis margins give uniform integrability on the normal tubes and axis/end scales. Outside arbitrarily small absolute-mass trims the actual K=0 Euler density converges pointwise at unchanged split points, except on the central principal-cut surfaces (measure zero), with bounded denominators. Uniform integrability plus this pointwise convergence gives continuity without requiring a differentiable moving cut. Since B and L₀ are continuous, every nonzero nonnegative test with sufficiently small support around u=0 has strictly positive second component in that same fixed direction. This applies to the unsubtracted weighted ε⁻⁹/² coefficient on the stated prescribed patch, not to a different contour, not to the full complex outer period, and not to all real u.

## Replay

Use the [canonical 718-row source TSV](../ht-h2-wheel-endpoint-stable-marginal/source_rows.tsv) and the [exact scale-adaptive charts](CHARTS.md). From this directory:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 compile.py ../ht-h2-wheel-endpoint-stable-marginal/source_rows.tsv lower lower.tsv
python3 compile.py ../ht-h2-wheel-endpoint-stable-marginal/source_rows.tsv upper upper.tsv
python3 lower_replay.py lower.tsv 9
python3 upper_replay.py upper.tsv 12
python3 offcore.py lower.tsv 9 600
```

Both independently compiled TSVs were byte-identical to the frozen numerator sources: lower SHA-256 `1a8231b5af8473a04f43aa63892391b33f9e6472bfae4d60571de35c8ebf7833` and upper SHA-256 `46d85ca92be8d6d65e55e1d8d91c68390d51d2e0495b669f90ebca6431fb4d90`. Three separate cold runs returned exit zero and reproduced all rounded-up rational bounds exactly. The 600-step off-core tree contains 2648 disjoint-interior accepted leaves; each adaptive step replaces a parent by its two complete children. The paired complex orientation in the theorem is essential; no assertion about the plain real part is made.
