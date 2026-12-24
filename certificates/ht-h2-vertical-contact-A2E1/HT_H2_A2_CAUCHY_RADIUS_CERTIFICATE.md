# Small exact Cauchy majorant for an explicit sign neighborhood

This is a staged alternative to evaluating hundreds of thousands of parameter derivative cells. It uses the same stipulated local one-edge vertical branch, exact angular jet and prior directed anchor margins. There is no finite differencing, quadrature, or slit choice fitted from data. The exact scan passed, certifying the explicit real parameter square of radius 2^-337.

Let d=2^-12 and use the closed complex polydisc |A-2|,|E-1|<=d. Set a=iA, C=A+E, T=-iE, b=-i C/(1+a), y0=E/C. Elementary triangle bounds give
```
|a|<=3, 2<=|C|<=5, 2<=|1+a|<=4,
|b|<=3, |y0|<=1, 1/2<=|T|<=2,
1/4<=|1+b|<=4.
```
The last follows also from 1+b=(1+T)/(1+a), with |1+T|>1. All widths and the channel recurrence thus extend holomorphically past the closed polydisc. For q real and fixed sides put s=2q-1 and L=-a(1-a)/(2(1+a)). Let U_1 and W_e be the exact branch values of the previous one-dimensional formula:
```
U_1= -i E [(1-q)+a q]/(1+a),
W_e=L s-a/2+e C sqrt((1+s²)/2).
```
At the anchor Im U_1<=-1/5 and Im W_e<=-2/5. For U_1, expand differences in E, in the numerator factor, and in (1+a)^-1 to get |U_1-U_anchor|<=3d, using |1+a|>=2 and |(1-q)+a q|<=3. For W_e, |dL/da|<=2 on the a-disc, since its numerator is 1-2a-a² up to a factor 1/2, and |1+a|>=2. The C and a terms then give |W_e-W_anchor|<=5d. It follows throughout the disc that
```
Im U_1<-1/8,   Im W_e<-1/4,   |W_e|<10.
```
Thus both compatible lower-half roots are holomorphic and bounded away from zero, including at the fixed half-interval endpoints. The compatible master is the integral of (1+i v²/E)^-1/2 over 0<=v<=1. Since |1/E-1|<=2d its argument has real part >1/2; the germ remains holomorphic and |M|<=2.

## Finite exact coefficient majorant

Use two auxiliary complex variables rho and W in the signed radial jet, with |rho|=1 and |W|=16. The longitudinal coordinate h=(W-L s+a/2)/(i C) satisfies |h|<=11. Before extracting the rho orders, remove the initial rho factors of ax, z, U, V exactly as in the signed compiler. The eight resulting width factors (using x=rho q, z=rho(1-q), y=y0+rho h) have modulus <=256: the nonstar factors are bounded by 39, U/rho by 147 using b(y0+rho h)(a q+1-q)+rho a q(1-q), and V/rho by 151 using W+rho V_2 with |V_2|<=135. In addition |U_1|,|U_2|,|V_2|,|W| <=256 on these auxiliary circles. In the auxiliary W circle this W is a polynomial variable, not the evaluated longitudinal pole W_e.

For each angular channel define an exact rational bound C_(r,s) by taking the absolute sum of every term in the fixed channel recurrence, using |T| and its inverse <=2 and |1+a|,|1+b| and their inverses <=4. Bound the rational and master coefficients separately and take their maximum. This loses cancellations but does not alter any actual channel normalization. Summing over the 1,985 rows of initial radial degree at most eight, define
```
B=sum |row coefficient| C_(r,s) 256^(i+j+k+l+m+n+p+q).
```
The radial coefficient of degree 6, 7 or 8 of the numerator in either channel is bounded by B, by Cauchy's coefficient estimate on |rho|=1 after stripping rho^6. The exact quadratic F formula has products of at most four bounded star factors, and sum of absolute numerical multipliers <128; hence |F|<=2^40 B on |W|=16. Its coefficient of W^k is at most 2^40 B/16^k. Only k=0,...,5 occur, so the factors 1/(k-13/2) have magnitude <=1.

In the one-dimensional contact integral each W coefficient gets the contour factor -e*pi/C, U_1^(-15/2), and W_e^(k-13/2). The above bounds give |pi/C|<2, |U_1^(-15/2)|<=2^24, |W_e^(-13/2)|<=2^14, and |W_e|^k/16^k<=1. Integrating q over two halves of total length one, summing at most six W powers, and combining the two channels with |M|<=2 gives total contact modulus <=2^88 B on the full polydisc. This is deliberately loose and still sufficient.

## Explicit small radius from the pinned anchor

On the inner half-polydisc, apply Cauchy's first derivative estimate in each variable with radius 2^-13, holding the other fixed. Each partial has modulus at most 2^101 B; their sum is at most 2^102 B. Set
```
b_bits=bit_length(ceiling(B)),  delta=2^(-(b_bits+130)).
```
Then on the real square of radius delta the total variation in either component from the anchor is at most 2^-28 by integration along the parameter segment. The proposed checker computes B exactly and compares 2^-28 to the smaller of the exact positive real margin and negative imaginary margin in the pinned anchor Taylor enclosure. This gives a conservative explicit radius if the scan passes. No numerical work is required.

Exact replay:
```sh
python ht-h2-A2-cauchy-radius.py ht-h2-full-T-edge-signed-rows-2026-12-22.tsv ht-h2-A2-contact-directed-taylor.json
```
The scope is this local vertical contact in a square about the certified parameter point. No different slit, generic parameter range, or physical contour is identified.
