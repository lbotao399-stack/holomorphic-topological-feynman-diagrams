# Certified transverse saddle at finite ratio b=7/5

At b=b_original/a=7/5, the actual separated four-terminal middle H has a unique stationary zero **in the joint (t,ξ) box**
|t−0.40823574|≤10^-8, |ξ+5.20996899|≤10^-8.
Here t=b_original/c_original. It is a true double zero and unfolds transversely with t. A local real-analytic saddle curve (t_*(b), ξ_*(b)) exists through this point. In a neighborhood of its phase there are two simple zeros for t<t_*(b) and none for t>t_*(b). This does not classify other zeros at these parameters, or show that this curve exhausts the earlier discriminant barrier.

## Exact interval argument

Use the same true finite rectangular weights as the earlier three-root check. Divide the amplitude mathcalH by √L(0)>0 to get F, preserving stationary zeros and the signs of H_t,Hξξ at them. The multivariate derivative replay gives on the full closed box
Fξξ>24/100000 and F_t>26/1000.
Set f=(F,Fξ), J=D_(t,ξ)f and P=((38,0),(-655,3781)), an invertible rational matrix. The rational interval check gives ||I−PJ||_∞<3/5 on the full box, and ||P f(center)||∞<(2/5)10^-8. Therefore the map z↦z−Pf(z) sends the box into itself and is a strict contraction (here z=(t,ξ)). Banach gives a unique stationary zero there, with strict positive phase curvature and positive partial pin derivative. The Jacobian determinant at that zero is F_t Fξξ>0, so the analytic implicit function theorem extends the stationary zero as a local branch in b. A separate stationary minimum for nearby fixed b,t is analytic since Fξξ>0. Its value increases in t because the total t derivative there is F_t>0. This establishes the adjacent local two-to-zero count. The splitting is
ξ_±−ξ_*(b)=±√[2F_t/Fξξ]√(t_*(b)−t)+O(t_*(b)−t)
with derivatives evaluated on the saddle and the O estimate for b near 7/5. One obtains it by the Taylor expansion at the analytic minimum, whose phase moves by O(t−t_*). No global zero count quoted.

The checker clears the rational weight powers with (1−q x)^p, p=2,2,1,0 and q=(b+1)t/[b(1+t)], then expands the remaining (1−q x)^(1/2−p). One t derivative either differentiates the rational coefficient or adds the exact factor (p−1/2)q_t x and raises p by one. Two phase derivatives use Leibniz before integrating. The exponential expansion through degree 100 and the binomial expansion through degree 99 are rational intervals with absolute remainder four times the first omitted-term enclosure, since the ratios of subsequent absolute terms are uniformly less than 3/4 (q<.51 and |ξ|<5.3). Moments are exact arcsine binomial and source-power integrals. The script rounds only outward to the 10^-24 rational grid and its assertions are rational, not float. Its printed decimal list is illustrative. The exact replay completed successfully.
