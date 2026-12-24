# Sixteen-loop one-point regression

The exact scorer check passed at the single nontrivial old-width quadruple (1,2,3,1), consecutively modulo 1000003 and 1000033. On each run all eight raw source channels agree with the independently assembled ungrouped 16-label compact contraction, the compact and raw polynomials each pass two internal abscissa holdouts, and the signed original integer fixed-source anchor agrees at b=1,5,13 before reduction. This is point validation only. It is not a lattice interpolation, directed Schwinger contraction, phase proof, or runtime forecast.

Portable replay from this folder (two per-prime ceilings of 30 seconds):
```
for p in 1000003 1000033; do
 EVEN_PROBE_PRIME="$p" timeout -k 5s 30s nice -n 12 node --v8-pool-size=1 --max-old-space-size=256 -e 'console.log(JSON.stringify(require(process.argv[1]).checkPoint([1n,2n,3n,1n])))' "$PWD/candidate_unlaunched.cjs" || exit
done
```
The actual one-core run completed sequentially with exit 0. Its JSON receipt has SHA-256 5302d9d01491ec25a7323dc7ba5b40ab6d302033ad2e308b49c64b8c324af469. No other point or grid was run.
