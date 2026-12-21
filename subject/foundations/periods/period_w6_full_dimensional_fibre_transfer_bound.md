# Full-dimensional transfer of the positive W6 fibre: a sparse rational lower certificate

Scope: the ten-dimensional positive W6 deletion period M and the complete three-dimensional x=t02,y=t03,p=t34/r fibre bound at unit outside parameters in period_w6_complete_hyperlog_fibre_rational_certificate.md. This result certifies an integrated contribution on a seven-dimensional outside region of side 14/53 for **each of its seven coordinates**, together with the entire three-dimensional fibre. It does not assert near constancy of the individual fibres or enclose the entire period from above. It bypasses all toric expansion and improves the earlier certified global lower bound >3·10^(-48) to **M>1.5·10^(-25)**.

## Uniform polynomial control for every interior fibre point

Let z consist of the six unaffected outside nongauge resistances (05,06,12,23,56,61) and the reunited rim resistance r=t34+t45. Keep t01=1. At each fixed (x,y,p) in (0,∞)^2×(0,1), define U(z)=U_d and F(z)=U_d^5 Q_d; in the original deletion density this leaves
M = 1/1716 ∫ r s(z)^2 F(z)^2/U(z)^12 dz dx dy dp.
Use a centered outside box Bδ=[1−δ,1+δ]^7 and let z*=1.

For any single ordinary nongauge resistance, with all other ordinary resistances fixed positive, the rank-one argument in period_w6_positive_projector_deletion_tree_audit_and_second_fibre.md gives Q=(1−θ)P4(θ), θ=Bx/(A+Bx), hence F has individual degree at most four. The argument applies to every retained edge here, not only 02: each is included as a column and nonbridge/nonloop; the cycle space dimension is five; the varied column vanishes at deletion and the remaining variation has rank at most four modulo that column. Successive interpolation in all ordinary variable resistances makes the separate degree bounds a joint polynomial identity. Substitution t34=rp and t45=r(1−p) therefore gives F degree at most eight in r, and degree at most four in each other outside coordinate. No r-dependence of the source is induced by this argument, since the original sources stay fixed.

All positive cotree monomials of U_d have total degree five in the original resistances. The effective r substitution preserves the total degree counting both split edges, and all variable substitutions are positive. Therefore uniformly in the entire fibre,
U(z) ≤ (1+δ)^5 U(z*).
Also r≥1−δ and 5≤|s(z)|≤16. Consequently the z-integrated physical density at fixed (x,y,p) is at least
(1−δ) · (25/256) · (1+δ)^(-60) · [∫_Bδ F(z)^2 dz / F(z*)²]
times the physical fixture density. The rigorous version multiplies through by F(z*)², requiring no division at fibre zeros.

## Exact interior evaluation norm, no large expansion

Rescale each box interval to [0,1]; the fixture becomes the midpoint, not an endpoint. For a polynomial of degree ≤d the exact square norm of evaluation at the midpoint in L²[0,1] is K_d=Σ_(j=0)^d (2j+1) P_j(0)^2, where P_j are ordinary Legendre polynomials normalized by P_j(1)=1. Orthogonality and Cauchy–Schwarz give the pointwise polynomial inequality. The two rational values here are K_4=225/64 and K_8=99225/16384, using P_(2i)(0)=(-1)^i binom(2i,i)/4^i. The tensor-product inequality therefore yields
∫_Bδ F(z)^2 dz ≥ (2δ)^7 F(z*)²/(K_4^6 K_8).
This uses only the surviving fibre value, not coefficients of the seven-variable polynomial. Since all terms are nonnegative, integrate over the complete fixture fibre using Tonelli. With L0=394539350110652974004660748477507/10^45 the previously certified fibre lower endpoint, the new regional/global lower bound is exactly
L = L0 · (1−δ) · (25/256) · (2δ)^7 / [(1+δ)^60 K_4^6 K_8].
Choose δ=7/53. Direct integer cross-multiplication gives 15/10^26 < L < 16/10^26. This is an interval for the explicit certificate number L, not an upper bound on the region or period. It improves the earlier lower certificate 3·10^(-48) by more than 22 orders of magnitude.

Replay exact comparison in JavaScript:
```javascript
const n=394539350110652974004660748477507n*46n*14n**7n*53n**60n*25n*64n**6n*16384n;
const d=10n**45n*53n**8n*60n**60n*256n*225n**6n*99225n;
if(!(15n*d<n*10n**26n && n*10n**26n<16n*d)) throw Error("certificate");
```

The inequality is collective: cancellation or loss of amplitude at individual nearby bases is allowed, so the certificate is robust without asserting uniform positivity at every outside point. All boundary limits in the fibre remain in the earlier certified integral. No special value or arithmetic consequence is inferred.
