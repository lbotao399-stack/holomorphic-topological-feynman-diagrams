# Exact geodesic-midpoint contraction for true-side K5 scores

In the original marked physical comparison A-E, let P=d(x,y), Q=d(x,z), D=d(y,z), X=s_x-(s_y+s_z)/2 and Y=s_y-s_z. The reflected scores are A=cosh X cosh Y and E=cosh(3Y/2). Here s is the axial Fermi coordinate defined by two opposite ideal anchor functionals. The original support is unchanged. Define

    h=D/2,
    R=arcosh[(cosh P+cosh Q)/(2 cosh h)],
    u_* = min{(P+Q)/2, R+(1/2) log cosh h}.

Then |X|<=u_* in every placement and every orientation at the fixed true shape. To prove it, let m be the geodesic midpoint of y,z. In the hyperboloid model with metric normalizing curvature to -1, write y,z=cosh h m +/- sinh h v, where v is a unit tangent vector at m. Pairing with x gives d(x,m)=R. For each of the two future null linear functionals ell_+,ell_- defining s=(1/2)log(ell_+/ell_-), up to an additive constant,

    ell(y) ell(z) = ell(m)^2 F_ell,
    F_ell = cosh^2 h - sinh^2 h [ell(v)/ell(m)]^2.

In the rest frame at m the normalized spatial component of a null functional has length one, so |ell(v)/ell(m)|<=1. Therefore 1<=F_ell<=cosh^2 h and |(s_y+s_z)/2-s_m| <= (1/4)|log(F_+/F_-)| <= (1/2)log cosh h. The axial Fermi metric is dt^2+cosh^2(t) ds^2, so |s_x-s_m|<=R. Also |X|<=(P+Q)/2 by the same metric, proving the minimum.

## Directed score and placement sign

For c=cosh(|Y|/2) in [1,cosh(D/2)] the original signed score obeys

    A-E <= cosh(u_*) (2c^2-1) - (4c^3-3c).

This is exactly the form of the existing sharp cubic envelope and is monotone in its coefficient cosh(u_*). Thus a directed upper on u_* can replace the old directed upper on (P+Q)/2 in the positive shape supplier without changing its weights, Haar placement mass, paired beta factor or geometric phase. In particular if cosh((P+Q)/2)<=9/4, the maxima of both cubic envelopes are at c=1, because the derivative is 4Bc-12c^2+3<=0 for c>=1 and B<=9/4. The reduction can be stated as a ratio of genuine score envelopes there.

The exact positive-score support also shrinks: if |Y|>=2u_*, then A<=cosh(Y/2)cosh Y=(cosh(3Y/2)+cosh(Y/2))/2<=E. This is a labelled placement statement for the actual signed score, rather than an average over unweighted orientations.

## Two exact examples

* At the opposite endpoint P=Q=log 2 and D=log 4, R=0 and cosh h=5/4. The old cubic upper is 1/4, the new one is 9/(4 sqrt(5))-1, and their ratio is 9/sqrt(5)-4<1/40. This endpoint is a collinear limiting shape, not a positive volume debit. Continuity preserves a strict gain in nearby nondegenerate shapes.
* At the ordinary equilateral shape P=Q=D=log 2, cosh R=5 sqrt(2)/6 and cosh h=3/(2 sqrt(2)). Exact elementary bounds give R<119/200 and (1/2)log cosh h<3/100, so u_*<5/8. The old cubic upper is 1/4 and the new one is less than cosh(5/8)-1 < (81/100)(1/4). Thus the true shape score envelope drops by more than 19 percent uniformly in placement.

This is an analytic upper for the original physical marked score at a fixed shape. No previously booked numerical supplier, global endpoint, or sign is changed without a matched integration or archive readback.
