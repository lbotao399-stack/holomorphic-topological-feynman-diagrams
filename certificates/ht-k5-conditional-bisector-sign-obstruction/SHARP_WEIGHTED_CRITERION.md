# Sharp paired criterion for the transverse-averaged full-u conditional

Use the original ordered pair x,y and the full-u conditional of OPEN_NEGATIVE_U_FIBRE.md, now averaged with simultaneous transverse reflection as in JOINT_TRANSVERSE_REFLECTION.md. The comparison direction here is E-A; the final regular contrast has the opposite sign. For the fixed pair write

    C=1+q_x q_y, Q=q_x+q_y.

Then C+Q=(1+q_x)(1+q_y)>0 and C-Q=(1-q_x)(1-q_y)>0, so C>|Q|. Up to a common strictly positive conditional pair factor, the actual reflected third-site profile is

    w(u)=w_0(u)[C+Q q_u],
    w_0(u)=(2/pi)P0(u)^(1/2) P3(u)^2
           * sech(t_u)/[2 cosh(s_u)(1-q_u^2)].

Here q_u=tanh(t_u)/cosh(s_u), the third-anchor Klein coordinate. This formula preserves the original marked profile and includes the simultaneous reflection of the outer pair; replacing w by w_0 alone in general would lose a true term.

Let sigma be the perpendicular-bisector isometry of the actual x,y pair. On the nearer-x open half let D_x<D_y, rho=f_k(D_y)/f_k(D_x)>1, W=w(u)/w(sigma u)>0 and lambda=(P0(x)/P0(y))^(1/2)>0. The common distance phase exp[-(k+1)(D_x+D_y)] is invariant under sigma. Pairing the two actual u placements gives, after factoring the positive w(sigma u) f_k(D_x), exactly

    W(rho-lambda)+(1-lambda rho).

No normalization choice or symmetry of w was assumed. In particular the exact pointwise sufficient-and-necessary sign tests on the folded integrand are as follows.

* If lambda<1 then rho>lambda and E-A is nonnegative if and only if W >= (lambda rho-1)/(rho-lambda). If the right side is negative the sign is strictly positive automatically. A useful rho-independent sufficient condition is W>=lambda, which gives strict positivity because 1-lambda^2>0.
* If lambda=1 the sign is the sign of W-1.
* If lambda>1 and rho<=lambda, the sign is strictly negative. If lambda>1 and rho>lambda the sign is nonpositive if and only if W <= (lambda rho-1)/(rho-lambda). A useful rho-independent sufficient condition is W<=lambda and it gives strict negativity.

For lambda<1, one geometric sufficient condition valid throughout the nearer-x half is

    w_0(u)>=lambda w_0(sigma u)  and  Q(q_u-q_(sigma u))>=0.

For lambda>1 the reversed two inequalities suffice for a negative sign. These simple sufficient conditions require a real geometric comparison of both profiles, not just a prescribed sign of Q. If the relevant folded sign is fixed on the whole nearer half, the corresponding sign holds after full-u integration, using the original finite conditional domain. The chamber factor exp(s_x-s_y)-1 preserves the sign whenever s_x>s_y.

## Two exact bisectors

For the axial-bisector pair x=(T,s), y=(T,-s) in (t,s) coordinates with s>0, sigma changes only s_u to -s_u. The nearer half has s_u>0, q_u=q_(sigma u), and w_0(u)/w_0(sigma u)=exp(3s_u). Since lambda=exp(-s)<1, the full averaged conditional E-A sign is strictly positive for either sign of Q. This is on the actual ordered chamber.

For the centered vertical-bisector reference x=(-T,s_0), y=(T,s_0), T>0, sigma changes t_u to -t_u. Now lambda=1, w_0 is even in t_u and the true outer coefficients give Q=0. Consequently W=1 identically, and the full averaged conditional vanishes. This example is at the chamber boundary; it supplies no pointwise sign upon entering the ordered chamber. It is also distinct from the unsymmetrized negative full-u conditional sign on a nearby open pair region.

The criterion preserves all original side distances and physical weights, but it is not an order for arbitrary bisectors. No global conditional or whole sign is proved and no ledger term is changed.
