# Arithmetic consequences of the positive q=4 zeta isolation

This note separates a graph calculation from the external arithmetic inputs. It is not a new proof of the irrationality of a zeta value.

The exact [positive three-graph identity](period_q4_positive_graph_zeta3_zeta5.md) for the four fixed normalized periods is
\[
2I_A+68I_B+5I_C=\frac56\zeta(5).
\]
The right-hand side is irrational by Aabir Fauzan's September 2026 [proof](https://doi.org/10.5281/zenodo.22826418), subsequently formalized in [Lean/Mathlib](https://github.com/domino14/zeta5) and [Isabelle/AFP](https://isa-afp.org/entries/Zeta_5_Irrational.html). Consequently the actual positive integrated graph combination is irrational, and the identity alone with this external theorem already implies at least one of the three individual periods is irrational. The graph identity itself provides no arithmetic approximation estimate for zeta.

There is a stronger inference using the separately external [numerical odd-zeta independence result](https://github.com/openai/math/tree/main/preprints/Algebraic-independence-of-odd-zeta-values-December-11-2026) and [Sutherland's independent verifier replay of the corresponding numerical theorem](https://math.mit.edu/~drew/leopoldt/#hoffmanbasis). Including the rational beta factors in the prism rows gives
\[
 I_B=\frac7{2880}+\frac{\zeta(3)}{120},\qquad
 I_C=-\frac7{720}-\frac{2\zeta(3)}{15}+\frac{\zeta(5)}6 .
\]
The affine coordinate matrix has rational determinant \(1/720\). Hence the two selected actual scalar graph periods are algebraically independent over the algebraic numbers using the external result; in particular both are transcendental. Equivalently they generate exactly \(\mathbb Q(\zeta(3),\zeta(5))\) as a field over \(\mathbb Q\). This inference uses the numerical independence result, not just independence in a motivic quotient. The other two fixed periods \(I_A=-7/120+\zeta(3)/20\) and \(I_D=-7/360+\zeta(3)/60\) lie in the single-\(\zeta(3)\) affine line and cannot enlarge the two independent coordinates. None of these fixed scalar identities asserts the same arithmetic for general signed or marked HT amplitudes.
