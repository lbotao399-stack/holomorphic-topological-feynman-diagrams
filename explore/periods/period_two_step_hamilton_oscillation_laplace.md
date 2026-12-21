# A concrete two-cotree oscillation with exact Laplace asymptotics

In the fixed K3,3+e edge order (01,03,13,23,04,05,14,15,24,25), partition the ten edges into the complementary Hamilton paths
   C0=(0,1,3,6,9), with vertices 4–1–0–3–2–5,
   C1=(2,4,5,7,8), with vertices 2–4–0–5–1–3.
Both are cotrees as well as spanning trees since their complements are spanning trees. Alternate C0 then C1 as cotree shifts starting from any convergent strict endpoint-balanced label at level q0 (e.g. one of the three strict q4 witnesses from the earlier note). Each single shift preserves strict proper-subgraph margins by the cotree bound, adds exactly two at both endpoint stars 0,1, and adds at least one at each trivalent vertex. Hence the balanced strict separator hypotheses remain true at every step. After k full oscillations, q=q0+2k and **all ten source labels have gained k**. The weighted separator is affine in the indices, so all six labels of either completed K4 also gain k. This schedule is distance k+O(1) in max index norm from every fixed original cotree ray at this level, since the latter adds 2k on its cotree and zero elsewhere. It is outside the previously ruled-out small-defect tubes.

## Exact saddle for the completed tetrahedra

For any fixed convergent K4 seed at level q0, the completed factor after k oscillations is
 I_k=∫ R^k dμ,    R=(∏_(e=1)^6 t_e)/U_(K4)(t)^2,
where μ is its positive q0 projective scalar density. In log chart x_e=log t_e with x_6=0, the sixteen cotree monomials each have weight one and each edge appears in eight of them. By AM–GM, U≥16(∏t)^(1/2), hence R≤1/256. Define φ(x)=−log(256R)=2 log(U/16)−Σ x_e.

The log-sum-exp Hessian at x=0 is 2 Cov(1_C), with C a uniform cotree. Edge indicator variance is 1/4; pairs sharing a vertex have joint inclusion 3/16 (two adjacent tree edges require one of three attachments for the last vertex), so covariance −1/16; disjoint pairs have joint inclusion 4/16 (one of four joins), covariance zero. Thus the full Hessian is L/8 with L the Laplacian of the line graph of K4, the octahedral graph. Its nonzero eigenvalues are (4,4,4,6,6), since the octahedral graph is K_(2,2,2). The chart cofactor is therefore det H=4³·6²/(6·8⁵)=3/256. In particular equality in AM–GM requires all cotree log weights equal, which by this positive chart covariance forces x=0. Thus φ has a unique nondegenerate global minimum.

The seed chart density is smooth with value 16^(−q0) at the saddle. For any small sphere, φ has a strictly positive minimum on it, and convexity along rays implies the same lower bound outside the sphere. The outside Laplace contribution is exponentially suppressed using the finite mass of μ. Inside, scale x by k^(−1/2) and use the positive quadratic Taylor bound. Ordinary dominated convergence gives the exact leading coefficient
 I_k ∼ [16^(1−q0)(2π)^(5/2)/√3] · 256^(−k) k^(−5/2).
There is no dependence on the detailed seed label in this leading constant, only on q0. All factors here are undecorated scalar graph periods.

## Full three-terminal source asymptotic

The weighted separator prefactor is
 Γ(q)Γ(b05)Γ(b15)/[Γ(q−h34)Γ(h34)Γ(h35)Γ(h45)].
At q0+2k, each b or h argument gains k and q gains 2k. The identity h35+h45=b05+b15 makes the sum of denominator's fixed shifts equal q0 plus that of the two small numerator shifts. Stirling therefore gives prefactor
  (2^(q0−1)/√π) · 4^k k^(1/2) (1+o(1)).
Multiply the two identical leading K4 asymptotics to get the original strict balanced graph:
   I_k(K3,3+e) ∼ [2^(12−7q0) π^(9/2)/3] · 16384^(−k) k^(−9/2).
This is an exact asymptotic of the positive scalar period itself. It does not determine the arithmetic coefficient cone, since rational intercepts and ζ3 slopes may each be much larger and cancel in the evaluated period. In particular it does not rule out, or assert, eventual positive-axis isolation along this periodic packet. No arithmetic independence or priority assertion.