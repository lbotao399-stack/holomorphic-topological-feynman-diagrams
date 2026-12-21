# Two-sided global physical mode-zero error of the rational half edge

Canonical fixed mixed K5 at label 2244343341, physical mode zero only.
Let I be the exact moving mode zero and I_L,m, I_U,m the rational
surrogates replacing only the projected half edge G_xu. Both ordinary
F kernels are kept exact; site weights and normalization are unchanged.
Then the following are certified additive errors:
[
egin{array}{c|cc}
m&I-I_{L,m}&I_{U,m}-I\hline
512&[0,.001975)&[0,.003421)\
1024&[0,.000399)&[0,.000724).
end{array}
]
These bound exact integrals of the surrogates, which are not evaluated
here; no new numerical bracket on the full period is claimed.

Use the exact rational sums and the angular tilt of the preceding
ht_mixed_K5_mode0_half_resolvent_selective_error_20261221.md.
At X=1-S, let z=sqrt(X) and v=2m atanh(z). Relative pointwise
upper excess and lower deficit before projection are exactly
2/(exp(v)-1) and 2/(exp(v)+1), respectively. Both functions decrease
with X; after weighting by X^(-1/2) as in the exact half kernel,
their projected expectation is nonincreasing in δ²=1-A-B by the
same monotone likelihood ratio proof in that note. At δ=0, the
angular substitution t=sin(theta/2) gives z=sqrt(2B)t, and the
exact G=8/(3pi sqrt(2B)). Bounding atanh z>=z, and extending the
positive t integral to infinity, produces separate relative
collision bounds
[
rac{G_U-G}{G}le rac{2}{3}rac{3pi^2}{8R_xR_um^2},
qquad
rac{G-G_L}{G}le rac{1}{3}rac{3pi^2}{8R_xR_um^2}.
]
Indeed int_0^infty v/(e^v-1) dv=pi²/6 and its plus-sign version
equals pi²/12, compared with int v/sinh(v)=pi²/4 for the prior gap.
The two ratios are separately sharp at coincidence asymptotically
by the same fixed-B dominated convergence.

Use the actual positive physical mass marginal D k(x) dx dr from
ht_mixed_K5_mode0_half_resolvent_global_finite_error_20261221.md,
where x=R_x,r=R_u, D<196 and k(x)=x(1/2+log(1/x)). The derivation
is a direct upper bound in the physical normalization through the
balanced real hyperbolic measures and the y height integration.
Take the disjoint ratio split x/a <=r<=a x with a=3/2, b=1-1/a=1/3.
In this sector the bound for the two errors is respectively 2/3 or
1/3 times D(3pi²/8)3log(a)/m², by exactly integrating dr/r and k(x)/x.

On either imbalanced sector the projected chord inequality
2δ>=|x-r| implies v>=mb s with s=max(x,r). Therefore the relative
errors are bounded by 2/(e^(mbs)-1) and 2/(e^(mbs)+1). Integrate the
short coordinate exactly: on r<x/a it contributes x/a, and on x<r/a
it contributes int_0^(r/a)k(x)dx=r²(1+log(a/r))/(2a²). For mb>=1,
bound log(1/s) by log(mb)+1/(mbs), and extend the remaining s integrals
positively to infinity. With
[
 M=(1/2+log(mb))/a+(1+log a+log(mb))/(2a^2),qquad
 N=1/a+1/(2a^2),
]
the imbalanced upper and lower additive errors are bounded by
[
 rac{2D}{(mb)^3}
 left[2zeta(3)M,w_2+zeta(2)N,w_1ight],
]
where (w_2,w_1)=(1,1) for the upper error and (3/4,1/2) for the
lower error. Integrability near zero follows before integration
from the s² and s factors. The moments come from positive geometric
summation in the minus-sign version; for plus, subtract exactly
2/(e^(2u)-1) from 1/(e^u-1), each separately integrable against
the required positive powers. No unbounded angular-pointwise error
was clipped to 1 for the upper surrogate.

For replay use zeta(3)<5/4 by sum-integral at n=2, zeta(2)<(22/7)²/6,
log a<203/500, log 3>1, log 2<7/10, and D<196 as in precursor.
Then the exact rational ceilings (lower,upper) are
m=512 (66241633/33554432000,28691339/8388608000),
m=1024 (107057401/268435456000,48584723/67108864000).
No terminal cutoff or large kernel computation is involved.
