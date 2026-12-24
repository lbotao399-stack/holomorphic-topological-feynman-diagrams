# Exact cross-arm four-loop period in the non-hub graph

In the already audited H=T=1 cross-arm graph and orientation, take blocks (y,x,w,a,b), edges [y,x,y−x,w,y−w,a,y−a,b−x,w−b], and test F=(z_a−z_y/2)(z_b−(z_x+z_w)/2) z_y(z_x−z_w). On this test the full exterior Ward contact is exactly

    −2 i π^(19/2) (16−π²) / 105.

This is the previously isolated one-dimensional quartic sector. The earlier packet controls absolute convergence, uniform internal cutoff removal, and the −i phase separately; the derivation below evaluates its positive magnitude and does not assume any weighted graph convention.

## Positive Schwinger reduction and all constants

After integrating the a and b arms, use q=x−w and remove the overall phase −i. The extra arm factor in magnitude is 4π² times u_y u_q/(|y||q|); the core has direct radial |y|^−3 and determinant product ℓ(x)ℓ(w), where ℓ(p)=(u_y bar z_p−bar z_y u_p)/2. The insertions outside the extra arms are z_y z_q. Work at |y|=1 by homogeneity in the hub flux. The overall prefactors before the following mixture computation are 2^5 Γ(3/2)^9 from real-block conversion magnitude and primitives, 4π² from the extra arms, and 1/2 from d'χ(v)=rχ'(r)/2. The absolute radial integral of −χ' is 1.

Represent the four core radials by Γ(3/2)^−1 ∫ s^(−5/2)e^(−|p|²/s)ds, and the factor 1/|q| by π^−1/2 ∫ t^−1/2e^(−t|q|²)dt. For the times on the x pair set S_x=s₁+s₂ and λ its conditional mean coefficient along y; similarly S_w and μ. Put l=λ(1−λ), m=μ(1−μ), δ=λ−μ, α=S_x l/2, β=S_w m/2. The x-pair Gaussian mass together with its times and Jacobian is
     
    [π^(3/2)/Γ(3/2)^2] S_x^(−5/2) l^−1 exp(−1/S_x) dS_x dλ,
     
and analogously for w. The q tilt has normalization D^−3/2 exp(−tδ²/D), D=1+2t(α+β). The tilted covariance calculation gives
     
    E[ℓ(x)ℓ(w) u_q z_q] = u_y bar z_y αβ D^−2 [1+tδ² |z_y|²/(2D)].
     
The external u_y z_y produces u_y²|z_y|². On the unit hub sphere its average is 2/15; averaging the additional |z_y|² gives 8/105, so after integrating directions the bracket becomes 1+(2/7)tδ²/D and a factor 8π/15 is extracted. The factor αβ cancels the l^−1 m^−1 and supplies S_xS_w/4.

Change variables X=1/S_x, Y=1/S_w, X=s v, Y=s(1−v), t=s τ, with v∈(0,1). The scale density is s^(1/2)ds; D=1+τK, K=l/v+m/(1−v); put B=τδ²/D. The scale integral is
     
    ∫ s^(1/2) e^(−s(1+B)) [1+(2/7)sB] ds
       = Γ(3/2)[1+(10/7)B]/(1+B)^(5/2).
     
Now z=τK/(1+τK), giving B=zδ²v(1−v)/M, M=(1−v)l+v m. The leftover density is M^−1/2 z^(−1/2)(1−z)^2 dλ dμ dv dz. Combining constants gives
     
    (2^5 Γ(3/2)^9)(4π²)(1/2)(8π/15)
       · [π^3/(4√π Γ(3/2)^4)] Γ(3/2)
      = 2π^(17/2)/15.
     
Hence the magnitude is (2π^(17/2)/15) J, with J the integral over the unit four-cube of the displayed density times f(B)=[1+(10/7)B]/(1+B)^(5/2). All changes and interchanges here act on the explicitly positive Wick representation and are justified by its established absolute integrability (or Tonelli after the Gaussian contraction).

## Compact rational two-dimensional master

Use ν=(1−v)λ+vμ and r=|λ−μ|√[v(1−v)/(ν(1−ν))]. Then M=ν(1−ν)(1−r²), r∈(0,1), and B=z r²/(1−r²). By exchange symmetry in λ,μ,v, retain λ≥μ and multiply by two. At fixed r,v the allowed ν interval has length
     
    1 − r²v/(1−v+r²v) − r²(1−v)/(v+r²(1−v)).
     
The Jacobian combined with M^−1/2 is [v(1−v)]^−1/2(1−r²)^−1/2. The arcsine v integral of this interval length equals π(1−r)/(1+r): either subtracted term integrates to πr/(1+r), by v=sin²θ. Therefore
     
    J=2π ∫_0¹ (1−r)/[(1+r)√(1−r²)] dr ∫_0¹ z^−1/2(1−z)^2 f(zr²/(1−r²)) dz.
     
With b=r²/(1−r²), substitute z=w², u=w/√(1+bw²), and finally u=√(1−r²) s. The square-root factors cancel and leave the rational compact master
     
    J=4π ∫_0¹∫_0¹ [(1−r)/(1+r)] (1−s²)^2 [1+(3/7)r²s²]/(1−r²s²)^2 ds dr.

## Elementary summation

The series in r²s² has nonnegative coefficients 1+10n/7. Integrating (1−s²)^2 s^(2n) gives 8/[(2n+1)(2n+3)(2n+5)], and partial fractions make the product
     
    (2/7) [1/(2n+1)+8/(2n+3)−9/(2n+5)].
     
The three series in r are shifted copies of atanh(r)/r. Consequently
     
    J=(8π/7)∫_0¹ [−(1−r)^2(r²+9)atanh(r)/r^5
                     +(1−r)/(1+r)(9/r^4−5/r²)] dr.
     
Treat this as the combined integrand, not split improper integrals. The coefficient of atanh has antiderivative
     
    F(r)=−log r−2/r+5/r²−6/r³+9/(4r^4)+3/4,
     
with F(1)=0. Integration by parts over [ε,1] leaves the logarithmic integral of log(r)/(1−r²), tending to −π²/8, and rational remainder 27/(4r^4)−12/r³+23/(4r²). That rational integral has primitive −9/(4r³)+6/r²−23/(4r), whose upper value is −2. Its lower divergences cancel exactly against the boundary −F(ε)atanh(ε); the finite part of the latter is +4, from the −2/r and −6/r³ terms. Thus the total integral is 2−π²/8 and
     
    J=π(16−π²)/7.
     
The separate positive-series check cross_arm_four_loop_positive_series_check.js uses the exact coefficient formula, a proven O(N^−3) series tail estimate and ordinary floating arithmetic for a numerical sanity check, not as a substitute for this analytic evaluation. It gives J≈2.7513151110. Multiplying by the normalization and the independently established phase gives the stated closed form. No other four-loop graph, entry-10 reduction, or arbitrary weighted graph sum is evaluated.