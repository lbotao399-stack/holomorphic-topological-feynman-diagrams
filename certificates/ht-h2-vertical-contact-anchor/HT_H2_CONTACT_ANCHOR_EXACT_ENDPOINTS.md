# Exact endpoint expression and fixed logarithm winding

Use the four Hermite polynomial numerators x_{e,j}(t) from the exact packet, with e=+ or - and j=rational or master. Write Q_e as in the conic proof, D_e=(t-i)^13 Q_e^6, C=3/2 and
```
g_e=-e 8^7 sqrt(32)/(2 C).
```
The supported real t endpoints are a_+=sqrt(2)-1, b_+=1, a_-=1, b_-=sqrt(2)+1. For all four endpoint evaluations use the algebraic lift
```
y_e(t)=sqrt((absQ+ReQ)/2)-i sqrt((absQ-ReQ)/2),
absQ=sqrt((ReQ)^2+4t²).
```
Each real square root is positive; Im Q=-2t<0 ensures strict positivity and pins the lower-half lift. There is no choice of a numerical branch in the endpoint formula. Define
```
A_j=sum_e g_e * [ y_e(t) x_{e,j}(t) / D_e(t) ]_(a_e)^(b_e),
R_j=g_+ res_(+,j)=g_- res_(-,j).
```
These are exact algebraic expressions. A deterministic endpoint checker can parse the pinned Hermite polynomial coefficients over Q(i,sqrt(2)), evaluate powers by Horner, and construct the positive-real radical expression above; no symbolic recognition of its value is required. A cheap optional exact check of the sheet is y_e²=Q_e and Re y_e>0>Im y_e. All denominators are nonzero by the earlier conic pole classification. The common one-edge contact is
```
pi [ A_rational + A_master M
     + (R_rational + R_master M) L ],
```
with the compatible Euler master M and the lifted logarithm L fixed below. The Hermite output's scaled residues and polynomials get the same g_e normalization.

## Winding of L

For the positive half use the divisor ratio R_+(t,y) from the endpoint-log proof, with r_1=i kappa, kappa=(11+6 sqrt(2))/7>1. Write y=m-i n with m,n>0, A=i(1-kappa), B=2(t-i kappa). Then R_+=(Ay-B)/(Ay+B). Along the entire positive-half arc,
```
Im(Ay conj B)=-2(kappa-1)(kappa n+t m)<0.
```
Therefore R_+ stays in the open lower half-plane, and the continuous logarithmic difference L_+ is exactly the difference of the principal endpoint logarithms of R_+ on that one arc. The lifted anti-map reverses the other arc and conjugates its logarithmic differential, so L_-=-conj(L_+) with no independently chosen shift. Thus L=2i Im L_+.

The algebraic differential dlog R_+=2 dt/[(t-i)y] also pins the sign and size of the winding. Its imaginary part is positive along the oriented arc because (t-i)y=(tm-n)-i(tn+m). Moreover Re Q_+(t)>3 and hence m>sqrt(3). Therefore
```
0 < Im L_+ <= 2(2-sqrt(2))/sqrt(3) < 1.
```
Consequently 0<Im L<2<pi. The lifted L equals the principal Log of the product K=K_+/conj K_+, but this equality follows from the proved phase bound; it was not imposed separately on the conic arcs. This expression is scoped to the stipulated local vertical branch at the anchor and does not select a physical Gaussian continuation or claim arithmetic independence of its terms.
