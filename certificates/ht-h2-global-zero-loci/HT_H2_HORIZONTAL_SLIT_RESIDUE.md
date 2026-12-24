# Horizontal-slit residue reduction

Fix the projective edge chart with q=x/(x+z), h=(y-t)/(x+z). Write V_1=X(q)+iC(h+h_0(q)), C=A+E>0 and X(q)=c_0(1-2q), c_0=A²/(1+A²). The exact constant-test residue jet is a finite sum c(q)V_1^gamma with smooth complex c and negative half-integer gamma<=-5/2. Put mu=gamma+1, and take the fresh principal branch with cut along the negative real axis.

The primitive in h is V_1^mu/[iC mu] off the cut. For X>0 it tends to zero at both ends and never crosses the cut, so the h integral is zero. For X<0 the lower segment ends at the argument -pi and the upper segment starts at +pi. The sum is the lower primitive minus the upper primitive:
```
[exp(-i pi mu)-exp(+i pi mu)](-X)^mu/[iC mu]
= -2 sin(pi mu)(-X)^mu/(C mu).
```
The continuation across X=0 is precisely the unique homogeneous distribution of degree mu extending this negative-axis power. To justify this, the angular half-power distribution has homogeneous degree gamma and can be integrated along imaginary lines with a cutoff then exhaustion: the tails decay uniformly on compact X sets, so the pushforward is homogeneous of degree gamma+1. Any discrepancy supported at X=0 would be a point mass derivative with integer degree -1-j, incompatible with the half-integer degree mu. Multiplication by the smooth q coefficient is after this pushforward. It follows that the exact one-dimensional integral is the sum of the terms
```
-2 sin(pi mu)/(C mu) * < (-X(q))_+^mu, c(q) >
```
on q in [0,1], with the homogeneous normal finite part about q=1/2 and ordinary endpoint integration. The real affine X slope is already included by evaluating the composed distribution (or use the direct linear rescaling with its Jacobian if changing integration variable). This is a signed branch-jump formula, not a principal value in h at X=0, and it asserts neither cancellation nor nonzero value for the actual summed coefficients. The vertical transported slit instead has no crossing for X nonzero and yields zero under the same primitive argument as a distribution.
