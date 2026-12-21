# Exact mixed tip/hub cross-arm family: the normalized ζ(2) channel returns

Take the H=T=1 cross-arm graph and add h pairs of length-two paths at its hub pair, and exactly one pair at its tip pair. Thus y is the hub separation, x,w are distinguished arm tips, there are 2h+1 additional hub arms a_j and three tip paths b_j, in addition to direct hub edge and the paths 0→x→y, 0→w→y. Orient/order [y,x,y−x,w,y−w, (a_j,y−a_j)_j, (b_j−x,w−b_j)_j] and vertex blocks (y,x,w,a_j,b_j). Then L=6+2h, V=8+2h, E=13+4h. The centered degree-L witness is
     
    F_h = Π_j(z_(a_j)−z_y/2) · Π_j(z_(b_j)−(z_x+z_w)/2) · z_y(z_x−z_w).
     
Using exactly the previously verified primitive/real/holomorphic conventions, its full exterior contact is
     
    (−1)^h i · [2π^(25/2+4h)/((2h+3)(2h+5))] · 4π S_h,
     
    S_h = [(30−19h−16h²)/5 + (3/8)h(h+2)π²] / [(2h+7)(2h+9)].
     
Thus the all-tip-pair extension with h=0 has the known +16iπ^(27/2)/315. The first mixed eight-loop example, h=1, is
     
    **−i π^(35/2)(9π²−8) / 3465.**
     
In particular the normalized rational-only tip-pair channel is not stable after adding a hub pair; the normalized π² coefficient is strictly nonzero for every h≥1. The rational coefficient is also nonzero for every integer h≥0 (positive at 0 and negative thereafter).

## Reduction and normalizations

The bivalent swaps on all inserted arms force oddness in their centered internal coordinates; the remaining degree budget is two. The tip and hub swaps have the corresponding odd character (three tip paths and 2h+1 hub paths respectively), leaving the centered-coordinate product times z_y(z_x−z_w) as the unique possible sector, exactly as in the previous cross-arm graphs. Thus this coefficient fixes the entire tensor up to the fixed normalization of that sector.

The integrations of added pairs produce bounded angular factors (2π)^(2h+2)(u_y/|y|)^(2h)(u_q/|q|)², q=x−w, with unchanged determinant signs for both even pair counts. Previous uniform cutoff-removal bounds apply because the factors are bounded, and the unintegrated added arm cutoff terms have the same O(R^−1) estimate. The extra real block phase is (−1)^(h+1) relative to the original four-loop cross-arm phase −i, giving the displayed (−1)^h i. Primitive constants, real conversions, and arm factors give π^(4h+4) relative magnitude; the base hub angular moment becomes 2/[(2h+3)(2h+5)].

For the exact Gaussian master, put N=2h+7. At |y|=1 use the angular weight u_y^(2h+2)|z_y|². Its normalized moments are E[u_y²]=(2h+3)/N, E[|z_y|²]=4/N, and E[u_y²|z_y|²]=4(2h+3)/(N(N+2)), by integrating the top cosine on [−1,1]. In the same tilted pair Gaussian as the one-tip-pair calculation, write σ=(α+β)/D, mean q=κy, C_xq=α/D, C_wq=−β/D, C_xw=2tαβ/D. The core Wick bracket for u_q³ z_q, after removing αβ/D² and the base hub moment, is precisely
     
    3σ + [3(2h+1)/N]κ² + (6/N)tDκ²σ
       + [2(2h+3)/(N(N+2))]tDκ⁴ .
     
This follows from the same Gaussian derivative identity for f(q)=u_q³ z_q and the three moments just displayed, so no new singular projection is required. The Laplace power adds 2t for 1/|q|³ instead of 1/|q|. Set earlier inverse common scale s₀, z=τK/(1+τK), B=τδ²/D. The scale bracket is
     
    3z + (6/N)s₀B[(2h+1)(1−z)+z]
       + [4(2h+3)/(N(N+2))]s₀² B²(1−z).
     
Integrating s₀ with Gamma(3/2), then using the identical compact rationalization, gives J_h=4π S_h, where
     
    S_h=∫₀¹∫₀¹ [(1−r)/(1+r)](1−s²)^2
       {3(1−r²)s² + (9/N)W[(2h+1)(1−s²)+(1−r²)s²]
          + [15(2h+3)/(N(N+2))]W²(1−s²)}
       /(1−W)^3 ds dr,   W=r²s² .
     
This is a strictly positive integral with the same convergence bounds as the earlier single tip-pair master.

## Summation and the ζ(2) obstruction

Define I_n=∫₀¹ r^(2n)(1−r)/(1+r) dr, B_n=8/[(2n+1)(2n+3)(2n+5)], and C_n=48/[(2n+1)(2n+3)(2n+5)(2n+7)]. Expanding the rational expression, the coefficient of I_n is
     
    3 binom(n+2,2) B_(n+1) − 3 binom(n+1,2) B_n
      +(9n/N) B_n +(18h/N) binom(n+1,2) C_n
      +[15(2h+3)/(N(N+2))]binom(n,2) C_n .
     
All split series converge absolutely since I_n=O(n^−2) and the displayed rational factors have sufficient decay. Put x=2n+1. The partial fractions are A/x+B/(x+2)+C/(x+4)+D/(x+6), sum of residues zero, with
     
    A=−3h(h+2)/(N(N+2)),
    C=9(19h²+112h−12)/(N(N+2)),
    D=−45h(3h+17)/(N(N+2)),
     
and B=−A−C−D. The known rule for the first three shifted atanh sums gives A(3/2−π²/8)−C/18. For the last shift subtract the (x+2) term, since the residues sum to zero; the additional exact elementary integral for 1/(x+6)−1/(x+2) is −2/25. One derivation: its coefficient of atanh(r) after summing is (1−r)^2(1+r²)/r⁷, with antiderivative vanishing at 1 equal to −1/(2r²)+2/(3r³)−1/(2r⁴)+2/(5r⁵)−1/(6r⁶)+1/10. Integration by parts leaves rational remainder [−25/r⁶+48/r⁵−50/r⁴+48/r³−21/r²]/30, with upper primitive value 2/9; the lower boundary finite part is −2/9−2/25, hence −2/25 after divergence cancellation. Thus
     
    S_h=A(3/2−π²/8)−C/18−2D/25,
     
which simplifies to the claimed exact formula. Its π² channel is exactly from the x=2n+1 residue: when h=0 that residue is zero, explaining the purely rational tip correction, whereas every mixed h≥1 makes it nonzero. This is a classification for any number of **hub pairs with one tip pair**, not yet for arbitrary numbers of tip pairs. No general weighted-graph or entry-10 assertion is made.