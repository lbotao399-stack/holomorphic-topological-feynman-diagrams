# The auxiliary coefficient on the mixed orbit

Use the [relative support of the seventh auxiliary power](../#support-after-the-rank-three-calculation). On the open of first jets of map rank at least three, take support at $F_0=0$ and at common-factor first jets of transverse rank two. In ordinary degree fifteen and principal weight twenty the supported relative group has dimension at most **fourteen**. Only exterior count four is needed. No extension across map rank two is assumed.

## Degrees and two translations

Use the [mixed letters and support shifts](../../quadratic/mixed-four.md#the-letters-before-fixing-a-cubic) with $T=4$, ordinary degree $D$ and scalar exterior count $k$. The invariant totals in effective weight, excess and half torus weight are
$$
                 (28-3(D-11),20-(D-11),0).
$$
The reflection character gives $k=D+5\bmod 4$. Thus the only possible counts at $D=15$ are $0,4,8,12$. Indeed after the two translations the five simple poles and the two translation duals cost $(6,-2,6)$ together. The fourteen cheapest extra exterior letters cost more than ten in effective weight. For the count-one differential use $D=14,16$ and $k-1,k+1$ on the two sides.

Use the [two leading translation equations](../../quadratic/mixed-four.md#two-translations-on-all-cubics) in the quadratic derivative variables. Write $Y=\partial_y$, $T_{0,0}=\partial_t$ for the translation tests, and $a,d$ for the coefficients of $y^3,t^3$ in the cubic. The two leading products are
$$
                       aD_\alpha,\quad dD_\rho .
$$
Both translation duals remain and neither of these products occurs in a reduced monomial. In particular count zero vanishes. We use ordinary inverse powers in the matrices. Differentiating a power $-j$ gives the factor $-j$, with the extra inverse power. A nonnegative exponent in a supported slot gives zero.

Here is the projection for the entire differential of increment one. Use the [compensated bracket and potential action](../../quadratic/mixed-anchor.md#the-commutator). In the differential of a word containing both translation duals, keep the terms that still contain both. This includes the trace on their exterior line. For either forbidden product apply the full equation of that translation to the word with the product removed, dividing by the coefficient of the leading term. In the equation use the action of the translation on **every** other exterior and commuting letter. Iterate until both products are absent.

To verify the rule, take the contraction of the leading Koszul complex with its top division in the stated order. Its homotopy $h$ removes one translation dual. The remaining part $N$ of the differential adds at most one such dual. Indeed the bracket of the two translations is zero on all retained coordinates by the compensated formula. In the transferred differential
$$
                        pN(1+hN)^{-1}i
$$
the first $N$ must preserve the number of translation duals. All subsequent $N$ must add one. After a division the only way to add it is the missing translation action. A bracket term using the other translation dual to do this would require the bracket of the two translations. This proves the rule. The other terms in each full translation relation lower the pole filtration or reduce a leading product at the same filtration, so the substitution is finite. In particular it works at the zero cubic. The program uses the common opposite sign on the two cochain maps.

## Finite ranges and ranks

After extracting the two translations and five simple poles, the largest remaining effective weight and excess in the three degrees are $13,19$. Distinct extra exterior letters have total negative contributions at worst $-6,-2$. Therefore no single remaining positive cost above $19,21$ respectively is required. The pole powers are bounded by these same budgets. For the Hamiltonian recursion each regular potential input has degree at most twelve. The binary degree cannot fall in a recursion step that includes integration in $t$, since the potential has no constant term. It can fall by one in the final binary bracket. On the boundary $t=0$ the largest required degree of a vertical Hamiltonian is thirteen, and taking its bracket uses at most one derivative of either coefficient there. The polynomial division by $z^p Z(y,0)^q$ increases the residual binary degree when it decreases the $z$ power. Thus the cutoff fourteen in the [coefficient generator](letters.py) suffices. The generator also checks the three weights of every retained term.

Let $L$ be the [signed length](../../quadratic/mixed-length.md#a-second-grading-on-the-letters) of the commuting factors. The differential preserves or increases it. At counts eight and twelve it suffices to use its preserving part. This gives
$$
                  89737=83021+6716,\qquad 7=7+0 .
$$
For count four all three consecutive spaces have $-3\le L\le2$, verified by unrestricted enumeration. Thus terms increasing $L$ by at most five suffice. The first ranks, using just the diagonal blocks, are

| $L$ | Middle | Incoming | Outgoing | Deficit |
|---:|---:|---:|---:|---:|
| $-3$ | 13978 | 11338 | 2640 | 0 |
| $-2$ | 38658 | 21571 | 16924 | 163 |
| $-1$ | 20304 | 6387 | 13882 | 35 |
| $0$ | 5577 | 901 | 4675 | 1 |
| $1$ | 544 | 59 | 485 | 0 |
| $2$ | 18 | 0 | 18 | 0 |

For the full triangular maps take first the incoming matrix and then the transpose of the outgoing matrix, with the same middle coordinates as rows. Choose disjoint pivot rows at each length by deleting the incoming pivots during the outgoing search. In each direction set the opposite pivot rows to zero in a vector annihilating the columns of the matrix. This restricts the rows and can only decrease the rank. Process the equations in decreasing length for incoming and increasing length for outgoing. At each step append all new allowed variables to a basis of the preceding kernel. Apply the current equations to these variables and the preceding basis. The rank gained is the number of variables including that basis minus the new kernel dimension. This is ordinary elimination, since later variables are absent from all previous equations. Every kernel is checked against the original equations. The increments beyond the diagonal ranks are $120$ and $65$. Thus the [two ranks](verify.log) give
$$
 \dim H\le 79079-(40256+120)-(38624+65)=14 .
$$
All computations are modulo $251$. The leading translation coefficients are units there by the pole bounds. The same is true of the coefficients divided out in the Hamiltonian recursion. The [sparse steps](../../quadratic/regular/pivot.hpp) precede [dense panels](panels.hpp) of width at most $160$. Forward products in binary32 satisfy $160\cdot250^2<2^{24}$. Reverse products in binary64 satisfy $60000\cdot250^2<2^{53}$. All residues are reduced between products. The [solver](solve.cpp) checks the consecutive products before elimination. The modular ranks give lower bounds over the rationals. Since the higher exterior counts are exact, the count filtration proves the bound on the full supported group. It gives no lower bound on the global class.

Run `bash replay.sh | cmp - verify.log` with Python 3, C++20 and Accelerate or CBLAS.
