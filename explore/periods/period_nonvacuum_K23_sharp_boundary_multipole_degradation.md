# Sharp deterioration on a three-terminal K2,3 boundary ray

Use the two stars of K2,3, selecting left spokes to terminals {0,1} and right spokes to terminals {1,2}. Put left conductance R on the spokes to terminals 0 and 2, and give all four other edges conductance 1. For every finite R>0 these restricted packets have no exactly shared source (the selected terminal pairs are different), so their quotient is the entire packet. This is a fixed-Schwinger-time analysis along a resistance-ratio ray, not an assertion about integrated amplitudes.

Ground terminal 1. Write terminal potentials as V_0=v+d and V_2=v-d, with hub variables a,b. The Gaussian energy is
R[(a-v)^2+d^2]+a^2/2+(b-v)^2+d^2+b^2/2.
Completing squares gives independent d,v,ε_a,ε_b, and
a=A v+ε_a, b=B v+ε_b, A=2R/(2R+1), B=2/3;
Var(d)=D=1/[2(R+1)], Var(v)=V=1/(A+B), Var(ε_a)=E_a=1/(2R+1), Var(ε_b)=E_b=1/3.
The two packets are invertibly represented as X=(v+d,a) and Y=(v-d,b).

Given X, v has conditional variance P=[1/V+1/D+A²/E_a]^-1=(4R)^-1+O(R^-2); this is direct addition of independent observation precisions for v. Since v-d=2v-(v+d), the conditional covariance of Y is C=[[4P,2BP],[2BP,B²P+E_b]]. The marginal covariance is M=[[V+D,BV],[BV,B²V+E_b]]. Squared canonical correlations are the eigenvalues of I-M^(-1/2) C M^(-1/2); these equal 1 minus the generalized eigenvalues of (C,M). For the small eigenvalue, take det(C-λ M). The nonzero determinant derivative at (P,D,λ)=(0,0,0) is -V E_b, while det C=4P E_b exactly. Hence λ_min=4P/V+O(R^-2)=5/(3R)+O(R^-2). This yields σ_max=1-5/(6R)+O(R^-2). The second channel contracts strongly: det Cov(X,Y)=-ABVD; det Cov(X)∼V/R and det Cov(Y)∼VE_b. The product of squared correlations is consequently 1/(3R)+O(R^-2), so σ_min=(3R)^(-1/2)(1+O(1/R)). Unlike full matched packets, the near-unit channel is not exactly shared at any finite R.

For normalized L² Wick transfer, the largest singular value on degree d is σ_max^d, hence the operator error from discarding all degrees above L is exactly σ_max^(L+1). With fixed tolerance 0<ε<1, the minimum retained degree obeys L=(6R/5) log(1/ε)+O_ε(1) as R→∞ (take logarithms and round). Thus linear growth in the conductance ratio is genuinely necessary and sufficient in this example; the deterioration is not an artifact of a coarse uniform inequality. In resistance variables the two changed spokes have resistance 1/R, so the example approaches a contraction boundary.