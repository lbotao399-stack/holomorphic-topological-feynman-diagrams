# Both strict physical regular signs on placements of one true shape

This is a genuine finite obstruction to any placement-independent mode-one sign on a fixed ordinary true labelled triangle. It does not determine the common-rotation or full Haar integral.

Put h=log(101/100), axial coordinates (-h,0,h), outer transverse values b_L=b_R=24/25, and b_M=-24/25. These are finite heights since |b_i|<1. The resulting triangle is nondegenerate and isosceles. Its base joins the two outer vertices and is exchanged about their common perpendicular bisector; the apex lies on that bisector on the opposite transverse side of the axial line. Set c^2=49/625. At these points
    A_M=cosh(2h)-576/625,
    A_L=A_R=cosh h+576/625.
The exact marks are U_M=cosh(3h)-cosh(2h)>0 and U_L=U_R=-cosh(3h/2)(cosh h-1)<0. Factoring the two cosh differences gives
    P/N = [1+2 cosh h+2 cosh(2h)]/[2 cosh(3h/2)]
        = 2 cosh(h/2)+1/[2 cosh(3h/2)] < 3.
For the inequality, cosh(h/2)<=cosh h=(101/100+100/101)/2<101/100, while cosh(3h/2)>=1. The first equality can also be read from the identity sinh(5h/2)/sinh(h/2)=1+2cosh h+2cosh(2h). For every beta argument w, K_M(w)^2<=2 A_M, while K_L(w)^2=K_R(w)^2>=2G_L and G_L>=A_L-c^2. Indeed K^2 is affine decreasing in w^2 because G<=A. With cosh(2h)-1<0.0002 and cosh h>=1, the rational comparisons give A_M/G_L<1/9. Thus K_M/K_L<1/3 and the full folded E-A score is strictly negative at every beta argument, making the A-E regular score positive at this placement for every finite mode.

For the same labelled true triangle the base is very short:
    cosh(D_base)=A_M/c^2
                <1+(0.0002)/(49/625)
                <1+0.1^2/2<=cosh(0.1).
Apply a hyperbolic isometry taking its perpendicular bisector (the altitude through the apex) to the fixed axial geodesic. This preserves each of the three labelled side lengths. In this placement the base endpoints have transverse heights +/-D_base/2 because the base crosses the axis orthogonally. The apex has transverse height zero and a different axial coordinate from the base midpoint. After axial reflection and translation if necessary, the axial sites are (0,0,Lambda) with Lambda>0, now with the apex at Lambda and with the two *base* labels tied at zero. The apex has score
    U_apex=1-cosh Lambda<0,
and each base score is positive and equal to
    U_base=[cosh(3 Lambda/2)-cosh(Lambda/2)]/2.
Their exact ratio is P/N=2 cosh(Lambda/2)>2, by the hyperbolic addition identities; no strict-sorting argument is needed at the base tie. Also the opposite true distance for either base label is the common leg D_leg, whereas for the apex it is D_base. Already in the first placement A_L>A_M and all c^2 are equal, so D_leg>D_base exactly. The actual marked weights now satisfy
    B_base=sqrt(cosh(D_base/2)) f_k(D_leg)> f_k(D_base)=B_apex,
using the strict increase of the genuine half-edge beta f_k. Therefore the folded E-A sum is strictly positive and the original regular A-E sum strictly negative at the relocated placement, at every finite k (in particular k=1). This direct comparison avoids relying on a strict-order limiting argument.

Both signs survive on open neighborhoods of their finite placements by the true kernel continuity; the all-positive common carrier (before or after boost elimination) does not change either strict sign. This is a shape-preserving change of relative placement, not a relabelling that changes the prescribed side lengths. A successful whole comparison must integrate the signed orientation weights; it cannot first prove universally one sign at each fixed true shape. No numerical run, ledger debit, or global sign is claimed.
