# Full pure scalar of the q3 five-star moving-heavy fixed-unit-anchor graph

In dimension 6, put the three hubs at \(0,1,z\), the sole unit edge at \(01\), and put five independent stars with powers \((1,1,2)\) (power two on the moving hub). This is a strict projective scalar graph: total position degree \(1+5(1+1+2)=21=3(8-1)\); any proper cut with three hubs and \(k<5\) leaves has degree \(1+4k<3(k+2)\), a two-hub cut is at most \(1+3k<3(k+1)\), and one-hub cuts are at most \(2k<3k\). The scalar convention multiplies the normalized position integral by \(\prod_e\Gamma(\beta_e)/\Gamma(3)=1/2\).

The complete scalar is
\[
 \frac{122}{35}\zeta(3)-\frac{152}{35}\zeta(5)
 -\frac{1054208}{30625}\zeta(2)^4
 +\frac{6816}{35}\zeta(3)\zeta(5)
 +\frac{18176}{175}\zeta(5,3)+\frac{52}{9}\zeta(9).
\]
The multiple zeta convention is descending strict summation (\(n_1>n_2>\dots\)). The outward rational Hölder enclosure printed by the offline replay is between 0.10376502558076746803047247 and 0.10376502558076746803047296. This is one complete actual graph, not a weighted sum or high-band projection.

## Exact reduction
With \(A=|z|^2,\ B=|1-z|^2,\ s=z-\bar z,\ X=\log A,\ Y=\log B,\ T=F/s\) and \(F=4iD_{\rm BW}(z)\), the star recurrence gives
\[
 S_3(1,1,2)=\big[(1+A-B)X+(1-A+B)Y+(1-A-B)T\big]/s^2.
\]
Raise to the fifth power and apply the usual normalized angular measure; the planar scalar is \(\int s^4 S^5\,d^2z/(24\pi)\). The standalone exact unsplit Stokes replay produces rational remainder zero, exactly 50 ordinary canonical cells and the single diagonal \(-71B(4,1)/945\). Independent centered raw construction produced the same cells earlier. The ordinary Fourier series and finite-weight extended double shuffle replay use no data table and give the stated six coefficients after adding the diagonal input
\[
 B(4,1)=-\frac{6912}{5}\zeta(5,3)+\frac{16704}{5}\zeta(8)-2592\zeta(3)\zeta(5).
\]
That previously established weight-eight diagonal input is also called \(P_{64}\) in the arithmetic-rank packet. The replay independently regenerates this input as well by the normalized ordinary square branch-jump polynomial, two-sided Mellin recurrence, and exact weight-eight EDS. No external table or prior hardcoded diagonal value is needed.

## Independent strictly positive direct check
Do not evaluate the recurrence formula near the real line numerically: it subtracts terms of order one in a numerator vanishing quadratically at fixed \(z\) approaching the real line. Use the cancellation-free formula below and retain the order of hubs explicitly: the approximately 0.206709 value in the all-allocation checks belongs to a fixed-hub-heavy graph, not to this moving-hub-heavy graph.

The independent one-star positive parameter integral is
\[
 \int_0^1 dx\int_0^1 dt\;\frac{t}{(1-t)x(1-x)+t(Ax+B(1-x))}.
\]
It follows directly by putting the moving-hub simplex coordinate \(\lambda_z=t\), \(\lambda_0=(1-t)x\), \(\lambda_1=(1-t)(1-x)\) in the positive star integral. Let \(a=x(1-x),\ v=(Ax+B(1-x))/a-1\); integrating \(t\) gives \((v-\log(1+v))/(av^2)\), with limit \(1/(2a)\) at \(v=0\) and a stable Taylor series there. Numerically integrate separately the two angularly projected upper unit disks, mapping the exterior by \(z\mapsto1/z\), taking the exact transformed Jacobian and powers in the replay. At the largest validation grid the two positive contributions are 0.058716096054073894 and 0.04504892952669363, total 0.10376502558076753; the agreement is numerical, independent of the exact Stokes/Hölder enclosure.

Cold replay files: [complete_plane.py](period_q3_five_star_complete_plane.py), [complete_EDS.py](period_q3_five_star_complete_EDS.py), [complete_Holder.py](period_q3_five_star_complete_Holder.py), [position_positive.py](period_q3_five_star_position_positive.py).


An independent cold replay reproduced the complete plane reduction, table-free extended-double-shuffle coefficients, rational numeric enclosure and stable positive parameter check.
