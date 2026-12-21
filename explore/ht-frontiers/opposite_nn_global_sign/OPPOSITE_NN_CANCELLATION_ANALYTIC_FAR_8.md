# Analytic/directed far onset 8 for original quartic cancellation NN

The previous onset 13 improves to **|u|/A≥8**, with physical Aρ(Ax)<−|x|⁻⁴/23,040,000. No middle-domain extrapolation is made. This uses a single directed native second moment, not an angular or width scan, and the same analytic signed central defect as OPPOSITE_NN_CANCELLATION_ANALYTIC_FAR_13.md.

For the normalized positive native pin law, E_native c²<59/250. To audit: retained unnormalized integral ∫K_native√G c² has exact upper 114483166236819632189467619668336312320/9507379501711720511225274040320000000000. Use the existing 64×128 directed adaptive native phase comparison with tail z>1−2⁻⁴⁸; the latter contributes <1/4,000,000 as c²≤1. The mass of K_native√G is exactly 25π/1536. On the grid's scaled integer coordinates, physical z is j/n, y is j_y/(2n), c²=(1−j_y/n)², and β−1=4 z² y/(1−z²). Thus the function moment in the companion replay uses the explicit endpoint upper on β−1 and on 1−c², then an exact square-root upper and c² upper. This calculation does not invoke the optional amplitude fallback.

At v≤1/16 the even binomial residual cost in K* is therefore less than
   (40/2079)(15/8)·4[1/39+(8/13)(59/250)]/(1−21/1024) v² < .0252 v².
Use A₀≥1 and |vL|/A₀≤1/8. All other inequalities in the previous analytic proof remain valid with v≤1/16 (notably λ≥5/6). The retained scalar now uses a maximal lower limit a=75/128. Its exact expression is
   S(a)=2[1−(1+a)^−4]/√a+16∫_(√a)^∞(1+q²)^−5dq.
Use √a<383/500<4/5 and the lower right-endpoint sum over subintervals [j/10,(j+1)/10], j=8,…,24; both contributions together give S(a)>2.409, with exact cross-products in the replay. The same native-layer multipliers thus produce a strict mixed defect >.00318v. The active Jensen error stays <.05v², giving
   −E*(v)+2K*(v)<−.00636v+.1004v²<−v/12000.
Applying the exact tent cubic moment 1/480 and 4A normalization yields the stated density bound. The result is independent of the directed intermediate-width fallback.