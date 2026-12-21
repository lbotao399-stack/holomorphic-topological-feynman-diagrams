# Exact even-order ladder through the K3,3+e ζ(3) pair

Use the repository edge order (01,03,13,23,04,05,14,15,24,25), the two original q=4 labels P=(1,1,3,1,1,3,3,1,3,3) and Q=(1,2,2,1,2,2,2,2,3,3), and physical scalar moments as in explore/circuit-general/k33e-nonpositive-stars/POLYNOMIAL_MOMENTS.md. At q=4+2k add k to every Schwinger index.

All k≥0 define strictly convergent graphs and rigorously screened polynomial separator factorizations into K4 pairs. The two deficits stay (2,0) and (1,1), since each endpoint has degree four. Position indices increase by k, w_i by 2k, h by k, and each output K4 Schwinger index likewise increases by k at every monomial. For the degree-two angular average, its monomial support over Q(q) already equals its support at q=4 (exact polynomial comparison in replay); thus no new output can appear from a cancellation special to q=4. The monomial-to-output map is injective: the first five indices of A recover ν and the first new index of B recovers i+j, and holding that sum fixed the next new edge recovers i. Hence all possible output labels are among the original 36 and 60 screened labels. They retain strict positivity and b<q, and convergence follows by additivity of margins with the unit-index q=2 K3,3+e and K4 periods, each strictly convergent. In particular both full ladders lie in Q+Qζ3+Qζ3² at all even q≥4.

The unweighted q=4 cancellation does NOT persist: the two ζ3² coefficients both become strictly negative at q=6 and q=8 (see exact table below). Thus no nonnegative nonzero combination of the same two unnormalized periods can cancel the formal ζ3² channel at either q. This is an exact obstruction to that proposed positive identity, not a statement of numerical independence.

With each actual period denoted P_q,Q_q and their formal ζ3² coefficients denoted p_q,r_q, the signed graph combination r_q P_q−p_q Q_q gives:
q=4: 41/37800 − 4ζ3/1575.
q=6: 9851/32591268864000 − 17ζ3/62868960000.
q=8: −867748571/148587002168135731200000 + 34799ζ3/7165654039744200000.
The q=6 and q=8 coefficients are nonzero, so each of these two graph pairs contains at least one numerically irrational period by Apéry, without specifying which. At q=6 the ζ3² coefficients are −3607/3234000 and −3/3850; at q=8 they are −2014346/23672273625 and −33284/876750875. The signed cancellation procedure is valid for every k; nonzero ζ3 coefficient has been established only at k=0,1,2. This family produces no formal ζ5 channel because each summand is a product of ordinary K4 moments.


The standalone replay `scripts/period_q4_pair_even_ladder_replay.py` includes the exact separator factorization, independent local Laurent coefficient extraction, and assertions for the three signed combinations. Run it with Python and SymPy.
