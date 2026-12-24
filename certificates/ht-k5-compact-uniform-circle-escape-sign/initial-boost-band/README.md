# Strict signed K5 boost mean on the full initial band

For the fixed labelled rational shape and its original signed marked rows, the twice-angle-averaged mode-one observable is strictly negative throughout the closed boost interval 0 <= tau <= 1/10. Its phase-included common directed interval is

    [-1497946202081513070,-838877089338801235] / 2^96.

This averages the two rotation angles at fixed boost and shape. It does not integrate the remaining Haar radial measure, assert a sign at each orientation, or assert a sign for every shape.

Build with `g++ -O3 -std=c++17 band.cpp -lgmpxx -lgmp -o check`, optionally use `./check --smoke`, then run `./check > replay.log`. The full clean replay exited zero and matched `band.log` byte for byte, SHA-256 `79a0edb9a9849c0b5931396540b5d2ef5ef4ef524aa5e9868ffed4df3cddd929`.

The angular signed rows, paired-root positive germ, and phase use the same inputs as the [separate midpoint band](../half-boost-band/README.md). On the real initial band the boosted disk radius is below 4/5, so the real normalized Poisson factors are bounded by 5 (the sharper rational template bound gives the strict individual cap), and the real row absolute sum is bounded by 6 after the original normalization. With the other angle held real, the separate z and w annular denominator variations are bounded by 1/2 and 751/996. Their paired-factor powers sum to 20, giving the two exact geometric alias terms checked in the program on the 384 by 256 grid; there is no assumption of joint annular continuation.

The exact Chebyshev coordinate is v=(1−tau)/(1+tau)=(10/11)(1+x/10), x in [-1,1]. On the E3 ellipse, |x|<=5/3. In the Cayley coordinate the denominator perturbation relative to the real center is bounded by (18/5)/6=3/5, using |lambda|/Re(lambda)<18/5 for the template Cayley factors. No paired factor vanishes there, so the branches continue from the fixed real positive germ. Numerators of each row have v degree 10; the complete analytic magnitude is bounded by 6*(7/6)^10*(5/2)^20 < 3*10^9. Thus the degree-39 interpolant's uniform error is below 2*10^-9 by the Chebyshev ellipse bound. All 40 node intervals include the separate angular alias error. The directed DCT, exact midpoint values and |T_k'|<=k^2 on 256 dyadic cells enclose the whole interpolant, and the independent ellipse remainder is then added. The uniform sign is not inferred from 40 node signs alone.
