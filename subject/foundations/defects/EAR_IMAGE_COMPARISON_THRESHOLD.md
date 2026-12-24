# Sharp noncentered BV mark comparison for the two odd-ear images

Use the passive two-edge erfc replacement and the original singly reflected 01 K4 reference core (active endpoint source, passive old internal sites). The internal ear mark is an odd BV function of the normalized real position, written f(x)=sgn(x)g(|x|). Here g is bounded BV on the positive half-line, with a one-sided value at zero and with distributional derivative dg of one nonzero sign away from zero. This is compatible with an even multiplier times the orientation sign. We compare the two **ear path image channels**, not the two different core reflection classes. The statements below are local complete-split comparisons. A fixed broad physical profile on a wholly collapsing site evaluates at its value at zero and does not generate this noncentered normalized mark by itself. No scale-dependent cutoff prescription or full simple-graph physical switch is inferred.

## Pointwise sharp comparison after pairing the BV measure

Discard the common global orientation sign and positive local normalization. For endpoint magnitudes x,y>0, denote by K_+(x,y) the erfc kernel against df with direct effective endpoint y, and by K_-(x,y) the same kernel with reflected effective endpoint −y. The derivative measure of f is even; its jump 2g(0+) at zero contributes identically to both channels and drops out of their difference. Pair its masses at b and −b for b>0. The direct pair of distance arguments is

    ( |x−b|+|y−b|, x+y+2b ),

and the reflected pair is

    ( |x−b|+y+b, x+b+|y−b| ).

They have the same sum. The smaller direct entry is strictly below both reflected entries and its larger entry strictly above both, since x,y,b>0. Thus the direct pair strictly majorizes the reflected pair. The function erfc(D/√s) is strictly convex for D≥0 (its second derivative is positive for D>0) and therefore the direct pair has larger sum of kernels. Integrating against dg on b>0 shows

    sign[K_+(x,y)−K_-(x,y)] = sign(dg),    x,y>0,

strict for every nonconstant monotone g. When dg=0 exactly, only the centered atom remains and the two channels coincide, recovering the centered sign-mark result. Under individual endpoint sign reversal the difference changes sign; under simultaneous reversal it is unchanged, by the evenness of df. Thus the comparison on all orthants is completely explicit. For a natural nonincreasing even bump the sign reverses relative to a nondecreasing radial multiplier; no monotonicity of the full odd f is assumed.

## Exact fixed-time and a-integrated comparisons

Let a>0 be the reflected core 01 conductance and C>0 its ordinary effective terminal conductance after deleting 01. Use complete ear split and effective ear conductance c=1/s. The old reference Wick factor, conditional on its two endpoint positions, is independent of these endpoints and has one strict sign, exactly as in DETACHED_ODD_EAR_EXACT_PERIOD.md; the ear factor can thus be compared under the endpoint Gaussian alone. The Gaussian density is proportional to

    exp[−a(x+y)²−C(x−y)²].

Pair the four endpoint orthants. On x,y>0 the difference of same-sign and opposite-sign Gaussian densities has sign C−a, because (x+y)²−(x−y)²=4xy>0. Therefore the complete endpoint-integrated two-channel difference at fixed all conductances has **strict** sign (C−a) times the sign of dg, aside from the common orientation/Wick sign. If a=C it is exactly zero, even with a nonconstant radial multiplier.

There is a sharp threshold for retaining this sign after integrating **all a>0** while holding the other core conductances and c fixed. The complete a-dependent scalar density outside the endpoint Gaussian is proportional to (a+C+c)^−5, as in the one-ear old-to-new determinant reduction; normalizing the endpoint Gaussian adds the factor sqrt a (sqrt C is fixed). Define the positive Laplace transform

    L_c(t)= ∫_0∞ sqrt a (a+C+c)^−5 exp(−t a) da.

At x,y>0, set t0=(x−y)² and t1=(x+y)². The a-integrated difference of quadrant weights has the sign of e^(C t1)L_c(t1)−e^(C t0)L_c(t0), since its positive remaining prefactor is exp[−C(t0+t1)]. The logarithmic slope of e^(C t)L_c(t) equals C−E_t a, where E_t is the exponentially tilted beta-prime law; its mean strictly decreases because its derivative is minus the variance. At t=0 the exact beta integral gives E_0 a=3(C+c)/5. Hence if

    c ≤ 2 C/3,

the quadrant difference is strictly positive whenever x,y>0 (even at threshold, the slope is positive at every t>0). The full endpoint-and-a integrated difference is therefore strictly of sign dg in this whole conductance regime. Nothing is assumed about the reference core orientation sign, which is common to the compared images.

This threshold is sharp for a **pointwise uniform quadrant** sign. At c>2C/3 the slope starts negative. It eventually becomes positive, since E_t a→0 by scaling a=b/t in the Laplace integrals. It crosses exactly once. Both pairs t0<t1 can occur arbitrarily below and arbitrarily above its crossing (choose x,y>0 with the prescribed squares); the pointwise weight difference therefore genuinely changes sign. This does not decide the full endpoint integral, or a full time sum including c>2C/3, in that regime. The sharpness identifies why the local majorization result does not by itself produce a complete single-label switch in the earlier simple K4 topology.

The exact replay check_ear_image_comparison_threshold.py checks the pair sums, erfc convexity, and beta threshold. The comparison assumes full split integration as in PASSIVE_EAR_ERFC_REPLACEMENT.md; a finite rectangular split cutoff would instead require the truncated kernel. Normalizations and original global real time-slot conversion are common to both compared channels.
