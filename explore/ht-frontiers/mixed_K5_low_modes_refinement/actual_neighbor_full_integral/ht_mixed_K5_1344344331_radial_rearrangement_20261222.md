# Uniform radial-rearrangement upper for the genuine 1344344331 period

Use the previous physical exchange proof and its explicit comparison
with the 2334343332 site measures, with no unbounded ratio dropped.
After multiplying by exp(s_u-s_y), the original three-edge damping is
bounded by exp[-(h_xy+h_xu)/2]. The original entire paired beta factor
is ≤1. Consequently, conditioning on x, the two remaining weighted
radial Laplace integrals factor exactly in this upper. Their site
masses are both M=π/(4√2), while the x site mass is π/4.

The true reference weights W_y and W_u are each at most
L=1/(2√2 π) everywhere. Indeed the Poisson factors have the elementary
pair products P0 P3≤1/4, P0 P5≤1/2 and P3 P5≤1/2. In the hyperboloid
model use P_i=1/[2(-V·n_i)], with V the moving unit future timelike
vector and n_i=(1,e_i) the future null ideal anchor. In the rest frame
of V, the angular Cauchy inequality gives
(-V·n_i)(-V·n_j)≥(-n_i·n_j)/2. The anchor spacings have
-n0·n3=2 and -n0·n5=-n3·n5=1. Thus
P0 P3 P5≤1/4 by multiplying the pair bounds and taking a square root.
For W_y use (2/π) sqrt(P0P3) sqrt(P0P5) sqrt(P0P3P5), and reflect for W_u.

For any density in [0,L] of mass M, the integral against e^(-h/2)
centered at any x is at most that of density L on the ball of mass M:
compare inside and outside the ball after subtracting the constant value
of the kernel on the sphere. This is an exact layer bound, uniform in x,
not a truncation that loses the ideal rim. The ball radius r satisfies
cosh r=1+M/(2πL)=1+π/4. Integrating 2πL sinh(h)e^(-h/2) gives the upper
M A with
A=(v+v^(-3)/3−4/3)/(π/4), v=exp(r/2).
Hence the full actual J/4 is strictly below π^(7/2) A² < 25.1.
No old integral bounding its ideal-singular profiles by an L² norm is used.

Replay: python3 ht_mixed_K5_1344344331_radial_rearrangement_20261222.py
