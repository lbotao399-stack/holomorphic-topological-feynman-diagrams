# Integer Bessel convolution / angular envelope benchmark receipt

Run one CPython 3.12.16 process, no worker pool or BLAS call, timing with time.process_time. Executor x86_64, AMD EPYC 9V74 80-Core Processor as presented in /proc/cpuinfo, CPU affinity 0–8 (9 available logical CPUs to the container). All three implementations were sequential; the shared Python angular caches were explicitly cleared between timed branches.

Input fixture: first 1,800 SHA-ranked labels from the 5,274 strict inverse-eligible q19 min-deficit-3 orbits, preserving SHA-sort ordering; ten-digit labels with newline have SHA-256 b11907ec1fc4b10dd834ab0d63c930e726cccdc67cacaca09d877281ae817d84. The exact gauge selector gives 1,763 distinct signatures, and integer angular envelope uses 2,505 distinct rational moment pairs.

The replay first tests ordinary Fraction shape and angular contraction, then dyadic integer convolution alone, then dyadic convolution with exact channelwise LCM scaling for angular contraction. All three return exactly the same signature values, and the final sorted period table hash is 019f464c8303e302d5bf27c7832836500debca4478c71f8d0b082c52e063da54. Measured CPU time in the single sequential benchmark: 3.817163013s Fraction, 2.433856678s dyadic-only, 1.802508373s combined integer envelope. Envelope denominator bit lengths were 72 and 49. These are measured with no inter-run wall-time claim and are not global bounds. Replay script k5_q19_integer_angular_envelope_benchmark.py requires existing strict K5 geometry and three-terminal modules.

A second cold run reproduced the exact hash and moment counts, measuring 5.573 s Fraction, 3.072 s dyadic-only, and 2.104 s combined. CPU times are run-specific.
