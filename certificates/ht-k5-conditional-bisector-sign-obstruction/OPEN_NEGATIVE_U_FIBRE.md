# Negative original E-A conditional coefficient on an open pair owner

Use the actual ordered x/y chamber and full-u conditioning of
ht_mixed_K5_EA_bisector_conditional_orientation.md. In the original physical comparison E=1344344331 versus A=2244343341, condition on two Fermi points x,y before integrating u, and retain the original u-profile

    W_u=(2/pi) P0^(1/2) P3^2 P5.

At mode k>=0 put j=k+1, D_x=d(x,u), D_y=d(y,u),
f_k(D)=exp(D/2) J_k(exp(-2D)), and

    F_i(x,y)=integral W_u(u) exp[-j(D_x+D_y)] f_k(D_i) dA(u),
    S_k(x,y)=F_y(x,y)-lambda F_x(x,y),
    lambda=(P0(x)/P0(y))^(1/2).

These are actual full-domain conditional coefficients as in the prior weighted identity. On the ordered chamber s_x>s_y, the original E-A conditional difference also includes the strictly positive factor exp(s_x-s_y)-1 and other common positive physical x/y factors. In the final regular contrast R_E-R_A=-W/120 the sign is reversed.

Take the reference points x_0=(-T,s_0), y_0=(+T,s_0) in (transverse Fermi height t, axial Fermi coordinate s), for any fixed T>0 and finite s_0. Their perpendicular bisector is the axial geodesic t=0. The isometric reflection sigma across it sends (t_u,s_u) to (-t_u,s_u), fixes P0 and P3, and interchanges D_x and D_y. The first two Poisson factors at x_0 and y_0 agree, so lambda=1. Their true Fermi distance formula shows that the region nearer to x_0 is precisely t_u<0. On this region the third Poisson factor satisfies

    P5(u) = sech(t_u)/[2(cosh(s_u)-tanh(t_u))]
          < P5(sigma u).

Hence W_u(u)<W_u(sigma u) on the whole nearer-x open half. The actual positive beta kernel satisfies that f_k is strictly increasing: J_k(m) is nonincreasing in m, exp(-2D) decreases with D, and the strictly increasing exp(D/2) factor is present. Thus f_k(D_y)-f_k(D_x)>0 there. By the full reflected pairing,

    S_k(x_0,y_0)
    = integral_{t_u<0} exp[-j(D_x+D_y)]
         [W_u(u)-W_u(sigma u)] [f_k(D_y)-f_k(D_x)] dA(u)
    < 0.

This identity does not replace the original profile by its symmetric average. Each full conditional integral is finite by the existing same-owner integrability result; strict inequality follows from a strictly negative integrand on an open set of positive area.

## Perturb to the physical ordered chamber

The factor exp(s_x-s_y)-1 vanishes at the reference pair, so the strict reference statement is about S_k only. The actual E-A conditional difference is strictly negative on a genuine open neighboring subset in the ordered chamber. To see this, perturb both x,y by at most epsilon in true hyperbolic distance. For each u, the corresponding D changes by at most epsilon. The prior beta bound gives 0<=partial_D log f_k<=k+1, so the positive integrands defining F_i are pointwise dominated by exp[3(k+1)epsilon] times their own integrands at the reference pair. This gives actual dominated continuity on any bounded perturbation neighborhood, without assuming that the naked anchor profile is integrable. Also lambda is continuous. Therefore S_k remains negative on an open neighborhood of the reference pair. Intersect that neighborhood with s_x>s_y; the intersection is nonempty, for example by a sufficiently small positive axial move of x from x_0 while holding y fixed. On it exp(s_x-s_y)-1 is positive.

The known axial-bisector construction supplies open regions of the opposite conditional sign, even after integration over all u. Thus pointwise-in-(x,y) positivity after a full reflected u average cannot prove the whole contrast in the actual carrier. This is a sign obstruction, not a bound on the net integral; no ledger term is changed.
