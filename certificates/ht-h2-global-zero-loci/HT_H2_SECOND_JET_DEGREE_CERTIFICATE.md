# Degree enumeration for the separated-edge second jet

Use scaled coordinates X=(x,z,h) with x,z>=0 and y_original=t+tau h. Write a=a(tau), b=b(tau), where tau=|u| and the chosen detuning sign is included in a,b. Put p=x+z. The scaled width factors for the literal signed numerator row are
```
tau a x, b(t+tau h), tau z,
a(1-tau x), b(1-t-tau h), 1-tau z,
tau U_tilde, tau V_tilde.
```
In particular
```
U_tilde=b(t+tau h)(a x+z)+tau a x z.
```
Every Taylor coefficient U_j of U_tilde has horizontal order at least one and h-degree at most one, and U_0=t b_0(a_0 x+z) has h-degree zero. The exact complementary star is affine in y_original, so every Taylor coefficient V_j of V_tilde also has h-degree at most one. V_0=W is affine in (x,z,h) with the detuning offset. The divisibility by tau of V follows from V(0,t,0)=0 at zero detuning. Horizontal order of V_j need not be positive.

For the row (i,j,k,l,m,n,p_row,q_row,r_channel,s_channel), the explicit initial power is d=i+k+p_row+q_row. Its initial nonstar complement factors are constant in h; every additional Taylor order introduces at most one further h. Each of its q_row factors V_tilde contributes at most one h already at initial order. Hence the h-degree of a contribution to the coefficient of tau^(6+e) is at most q_row+6+e-d. Any such contribution has horizontal order at least i+k+p_row>=5: the factors x^i,z^k and each of the p_row Taylor U factors all supply a horizontal factor. Multiplication by the angular channel coefficients, which have no x,z,h dependence, does not change these bounds.

The pinned full signed TSV has the following exact initial support counts (the columns are q_row=0,1,2,3):
```
d=6 :  48   0   0   0
d=7 : 286  85  84   0
d=8 : 467 494 355 166
```
The input SHA-256 is 9b59041716ee799325247f7e348585701ac9048d8d49357ddce509d3879bab75. The counts can be reproduced by grouping the two keys (i+k+p_row+q_row,q_row) and counting rows; the full-table minimum of i+k+p_row is five. Therefore, writing N/tau^6=N_0+tau N_1+tau²N_2+..., the h-degree bounds are (0,2,3) and the horizontal-order bounds are (5,5,5). In N_0 the h-independent horizontal degree is exactly six whenever that leading coefficient is nonzero.

## Star correction and moving normal distribution

Let nu=11/2. The first star inverse factor expands as
```
U_tilde^(-nu)=U_0^(-nu)(1+tau B_1+tau² B_2+...),
B_1=-nu U_1/U_0,
B_2=-nu U_2/U_0 + nu(nu+1)(U_1/U_0)^2/2.
```
Since U_0/p is bounded away from zero on the inward horizontal sector, the ratios U_j/U_0 do not lose powers of p. Their h-degree is at most one. Define P_0=N_0, P_1=N_1+B_1 N_0, P_2=N_2+B_1 N_1+B_2 N_0. Their h-degrees remain (0,2,3) and each has horizontal order at least five.

For the second star set T(W)=W^(-nu) with the fixed transported vertical slit, interpreted as the homogeneous normal distribution. In the real two-component normal coordinates, write V_tilde=W+tau V_1+tau² V_2+..., with each V_j affine in h. The exact pullback Taylor coefficient is obtained by the ordinary chain rule with real distributional normal derivatives: if subscript a denotes a real component and partial_a differentiation in that component, the second coefficient of the full product is
```
U_0^(-nu) * [
    P_2 T
  + (P_1 V_{1,a}+P_0 V_{2,a}) partial_a T
  + (1/2) P_0 V_{1,a} V_{1,b} partial_a partial_b T
].
```
Repeated normal indices are summed. The component coefficients multiply the differentiated pullback; the normal derivatives are not replaced by an off-slit holomorphic rule. The formula follows by differentiating the exact real-submersive normal pullback in its smooth chart, initially in the absolutely convergent angular regulator range and then continuing, or directly by changing coordinates in the dual test. The largest respective h-degrees are three, three, and two. Each coefficient before U_0^(-nu) still has horizontal order at least five. This degree accounting is sufficient for the vertical tangent primitive argument through h³, including the real normal derivatives of its distributional zero moment. It does not force a corresponding result for a horizontal reset or for a physical contour.
