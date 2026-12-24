# Large-R regular angular overlap and its two-source crossover

This note pertains to the negative-imaginary fixed phase T=−iε and the genuine double-scale chart X=x+z=εR, t=(z−x)/X, v=(y−y0)/X, y0=ε/(1+ε). It works on one regular angular neighborhood of (t,v)=(1/2,1/2); no angular-pole or full-cube matching is inferred.

## Large-R asymptotic of the exact leading double model

Keep the physical Euler angular normalization. The first surviving singular angular source is ε³ times the degree-12-in-R polynomial P3(A,B,C), after extracting its phase exp(−9iπ/4) and the radial measure/star factors. Here (A,B,C)=(R(1−t)/2,1+Rv,R(1+t)/2). Write the polynomial as sum A_j(t,v)R^j, 6≤j≤12. At ε=0 the scaled first Cartesian stars are U0=R²(Q0+B0/R), V0=R D0, with
Q0=−(t+i)v/2+i(1−t²)/4, B0=−(t+i)/2, D0=t/2+i(v−1/2).
At (t,v)=(1/2,1/2), Q0=−1/8−i/16, D0=1/4, and exact A12=3137/3936092160−i/1802240≠0. Hence on a fixed sufficiently small compact neighborhood K, contained in v>0 and |t|<1, both leading stars are nonzero and off their respective principal cuts; the exact perturbations preserve that property for R large and εR small. There the limiting model density per dR dt dv is

R^−5/2 [ S0 + S1/R + O_K(R^−2) ],

with S0=exp(−9iπ/4) A12 Q0^−11/2 D0^−11/2/2 and S1 the same expression with A12 replaced by A11−(11/2)(B0/Q0) A12. The R>Rcut tail of this model is absolutely O(Rcut^−3/2) on K. Individual angular factors are principal powers; all radial normalizations here are positive.

The restriction is essential. Q0 zeros are precisely (0,1/2), (−1,0), (1,0) in the physical limit wedge; D0 vanishes at (0,1/2). Their cut curves respectively are v=(1−t²)/2 with 0<t<1 and v=1/2 with t<0. The common diagonal zero and the separate axes are excluded from this regular proof.

## The actual density crosses over to an ordinary endpoint source

There is another exact leading term in a simultaneous ε,R limit. The K=0 regular Euler branch has angular leading J00=2π/1287. All 718 K=0 source rows have weighted Cartesian degree a=i+j+k+2p+q=18. Their complete signed homogeneous polynomial D18 uses U0's homogeneous quadratic and V0's homogeneous linear part, and has 124 nonzero monomials. Its exact value at Cartesian (1,2,3) is (−7065+13275i)/2. At the chosen angular anchor this means B18=(−7065+13275i)/(2·4^18), nonzero, where B18=D18((1−t)/2,v,(1+t)/2). This regular term is the angular-limit endpoint background: it uses the T=0 value J00 and the homogeneous limiting stars. Its leading density is ε^(9/2) R^(7/2) A0, where A0=(2π/1287)B18 Q0^−11/2 D0^−11/2/2. It is not part of the negative double-scale singular P3.

The ratio of the regular and singular radial scales is ε^(3/2)R^6. Let R=ε^−1/4 r, with r in any fixed compact positive interval. The exact actual cube density in the scaled variables dr dt dv, on K, is

ε^(27/8) [ r^−5/2 S0 + r^(7/2) A0 + O_K(ε^1/4) ].

To prove this, for each source row and each angular branch let h=K for the regular and h=9/2 for the singular branch, E=a+h−27/2. The candidate scale per dR is ε^E R^(a−29/2). The nominal singular E=2 terms cancel at zeroth order as a polynomial; their first derivative is included in P3. Remaining higher derivatives insert at most one R per additional ε and are therefore down by εR=ε^3/4 on this scale; their lower R coefficients are down by 1/R=O(ε^1/4). Both normalized exact stars differ relatively by O_K(1/R+εR) and stay off cuts. The exact exhaustive source check gives E−3−(a−12)/4≥1/4 for all other raw branches after removing the singular E=2,3 rows and the regular K=0 rows. Higher analytic branch corrections obey the same or stronger bounds. The coefficients and both branch phases are the Euler-normalized ones. This proves the two-term expansion without cancellation assumptions for the omitted rows.

Thus the P3-only approximation is not uniformly leading even on this regular angular compact when R reaches order ε^−1/4. It meets a genuine ordinary endpoint term there, not a newly established nonzero finite correction. This calculation neither subtracts that endpoint term globally nor resolves the doubly singular angular directions or transition to the outer tube.

Replay: provide the independently reconstructed compact Rows pickle. It asserts A12 and both off-cut stars, the actual K=0 degree-18 signed anchor and row counts, and the all-branch 1/4 crossover gap.

An independent exact replay on the reconstructed source cache completed with both checks passing. This is a compact actual-density expansion, not an integral over the cut or diagonal, and not a new finite part.
