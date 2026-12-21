# Positive beta combination canceling every lower zeta channel

Use the positive graphical moments P_(A,B) defined in period_k33e_zeta5_positive_beta_moments.md. For any polynomial radial weight W(x)=1+Σ_(j≥1)w_j x^j, the linear functional
P[W]=(2/5)∫_ℂ D(z)^2 |z|^(−2) W(min(|z|²,|z|^(−2))) d²z/π
has exact symbolic expression
ζ(5)+(2/5)ζ(4)Σ w_j/j +(1/5)ζ(3)Σ w_j/j² −(1/5)ζ(2)Σ w_j/j³
+ (1/5)Σ w_j[h_j^(1)/j⁴−h_j^(3)/j²],
with ordinary harmonic sums h_j^(k). This is the exact shifted Fourier/partial-fraction formula proved in the preceding note. Because constant term is one, the ζ(5) coefficient stays one. Positive weights can have W−1 change sign, unlike the suppressing-only class 0≤W≤1 for which the ζ(4) channel cannot cancel.

## Quartic and manifestly positive beta coefficients
Let Q(x)=x−24x²+81x³−64x⁴. Direct rational arithmetic gives Σ w_j/j=Σ w_j/j²=Σ w_j/j³=0 for its four nonzero coefficients. Thus W_ε=1+εQ has only ζ(5) and a rational shift:
P[W_ε]=ζ(5)+ε·7/540.
For the rational term, the four contributions in order are 0,9/10,−69/40,181/216, whose sum is 7/540. For |ε|≤1/340 positivity is immediate from |Q|≤170 on [0,1]. A more useful endpoint-suppressing choice is ε=1/6:
W=(1−x)(64x³−17x²+7x+6)/6
 =(1−x)^4+(25/6)x(1−x)^3+(5/2)x²(1−x)²+10x³(1−x).
This is pointwise positive for 0≤x<1 and vanishes at 1, with nonnegative beta basis coefficients. It yields the exact four-term positive combination
P_(0,4)+(25/6)P_(1,3)+(5/2)P_(2,2)+10P_(3,1)=ζ(5)+7/3240.
In particular the positive beta combination uses no sign-changing integration weight and no subtraction of lower zeta values outside the integral. The **increment** Q changes sign, as seen by testing its cubic factor Q/x at 0,1/10,1/2,1 with alternating signs. This is permitted and necessary to avoid the earlier suppressing-weight obstruction. Interpolating between W=1 and this W gives positive rational-weight family for 0≤ε≤1/6; allowing small negative ε gives the opposite rational shift without harming positivity.

This degree four is minimal among nonconstant polynomials with constant term 1 cancelling all three formal channels. Indeed in degree d≤3, the matrix with rows j^(-1),j^(-2),j^(-3), j=1,...,d, has full column rank, a Vandermonde system after extracting the nonzero j^(-1) from each column. Likewise a nonconstant cancellation of only ζ4 and ζ3 needs degree at least three. The cubic Q₃=x−8x²+9x³ attains it, with P[1+εQ₃]=ζ(5)−ε ζ(2)/15+13ε/120, and positivity for |ε|≤1/36 by the coefficient norm.

The cancellation is exact at the symbolic-coefficient level and is also an exact identity of real values by the integral formula. It uses no numerical fitting or assumptions about arithmetic independence. Because this constructs a bounded deformation of the original moment and not a sequence of small integer linear forms, nothing here proves irrationality or gives the needed denominator/error asymptotics.
