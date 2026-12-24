# Unique transverse fixed-ratio source-origin crossing

At b=6/5 there is exactly one time in the closed fence [0.61838494,0.61838496] at which the signed physical source has a zero at phase xi=0. This is a simple root crossing the phase origin, not a finite real discriminant or a fold. The [separate discriminant exclusion](../ht-four-terminal-global-to-thirty-one-fiftieths/README.md) certifies F_xi≠0 at a phase zero in this entire time range.

The older origin fence provides strict opposite endpoint signs. With z=1/b=5/6, q=(1+z)t/(1+t), and the exact normalized elliptic-moment factor P0 in the checker, the Riccati identity yields 2q(1−q)*dP0/dq at fixed z. An exact Bernstein bound over the entire fence, using directed elliptic moment intervals, puts that expression above 1.669078860327. Since dq/dt>0 and the omitted source normalization is regular positive, the time derivative at the origin crossing is nonzero. The uniqueness and transversality claim is within this stated fence at this fixed b, not a full branch classification in time or ratio.

Run `python3 -IB check.py`. The final directed derivative fence appears in [result.log](result.log).
