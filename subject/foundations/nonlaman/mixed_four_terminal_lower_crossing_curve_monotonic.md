# The lower constant-channel crossing is strictly monotone

For the actual finite-pin constant C in the named separated middle matched source, write b=b_original/a and t=b_original/c_original. The unique simple lower crossing t_*(b) for **1<b<7/5** is analytic and strictly decreasing everywhere. The endpoint derivative limits are
lim_(b↓1) t_*'(b)=−1/3,    lim_(b↑7/5) t_*'(b)=−225/34.
This classifies the constant-channel curve, not real-source zeros of H.

## Exact sign in the whole lower-root region

Use A,B,m(q), r=−A/B from the full-ratio classification and D_b=−A_b B+A B_b. The lower root lies on the positive-B branch with r=m. In h=b−1, y=(1−t)/h, the previous proof already places it in y≤3, and r_t−m_t>0 there. The potential problem for r_b is y near zero; this part of the phase-independent pin chart cannot actually contain the lower root.

Indeed for h≤2/5 and 0≤y≤1/4, q≥108/133 and the exact positive elliptic series gives m(108/133)>3/5. The replay verifies that the tensor Bernstein maxima of (A+(3/5)B)/h² and (A+B)/h² on [0,2/5]×[0,1/4] are respectively −4/25 and −5/4, after substituting b=1+h,t=1−hy and canceling h². Since 3/5<m<1, A+B m<0 throughout that rectangle, so C>0 and the unique lower root satisfies y>1/4.

On the remaining rectangle [0,2/5]×[1/4,3], the exact minimal tensor Bernstein coefficient of D_b/h³ is 39/4>0. Thus at each actual lower root r_b=D_b/B²>0. Meanwhile q_b<0 makes m_b<0 by strict monotonicity of the tilted mean. The already certified r_t−m_t>0 gives
t_*'(b)=−(r_b−m_b)/(r_t−m_t)<0.
The phase labels and real-root count of H play no role.

## Derivative limits

At b=7/5 the previous analytic crossing finishes at t=0 with the computed derivative −225/34, so the upper endpoint limit follows. At b↓1 the established ratio y→1/3 puts the root in a common compact y interval away from zero. On that scale B/h² tends to 8/3 at the limiting point; the exact scaled polynomials D_b/h³ and D_t/h³ tend to 128/9 and 128/3, respectively. Thus r_b and r_t are both of order h^-1, with leading ratio 1/3.

The mean derivatives are negligible relative to that order. Set δ=1−q, which is comparable to h on the bounded y interval. The tilted normalization ∫(1−qx)^−1/2 dx/√[x(1−x)] tends to infinity. Its first q derivative is O(δ^-1): split x≤1/2 (bounded) and x≥1/2, where 1−qx≥δ+(1−x)/2 and ∫₀^(1/2) v^-1/2(δ+v/2)^-3/2 dv is O(δ^-1) by scaling. Covariance gives 0≤m_q≤the corresponding logarithmic derivative of that tilted normalization, so m_q=o(δ^-1). Since q_b and q_t stay bounded, m_b and m_t are o(h^-1). Substitution in the implicit slope formula therefore yields the exact lower endpoint derivative limit −1/3, not just the ratio of finite differences.
