# Fourteen-loop rational anchor: twelve full positive compensated coordinates

Take the actual signed fourteen-loop graph of the [six-path internal-width example](n14_complete_six_internal_width_obstruction.md). Use the [all-even compensated construction](all_even_compensating_return_complete_positive_fibers.md) with the fixed rational source references \(\xi=1000\) and \(g_0=1\). All twelve free coordinates in the positive conditional fiber of thirteen original widths are integrated, following the stated compensation of the old return against the weighted crossing mean. The thirteen widths are the six added crossing leaves, six added internal widths, and the old return edge. This is not the independent product of all thirteen positive axes.

The complete \(g,u,q\) integrations leave \(b^{-2}B_6(v)\,dv\) times the same signed active kernel; \(b=(1000+v)^{-1}\), with \(0<v<6\). The effective b interval is therefore \([1/1006,1/1000]\). On the inactive \(v<1\) piece the recovered relative differential, up to the fixed normalization, is
\[
 \eta_{6}=\frac{(1/b-1000)^5}{b^4}R_6(w,b)\frac{db}{Y},
 \qquad Y^2=q(w,b).
\]
The actual fourteen-mark signed residue uses the single physical precision exponent \(17/2\). Its numerator vanishes to order at least three at \(b=0\) from the six new Wick marks. The only possible raw residues are opposite at the two points over \(b=0\), each at most a sixth-order pole. The cubic branch poles are second kind, and infinity is regular. The Hermite primitive denominator can be taken to be \(b^5 L_1^{13+j}g_{\mathrm{active}}^{19+j}\) at jet \(j=0,1\), with the three residual basis classes \(db/Y,b\,db/Y,db/(bY)\). The cleared identity is checked at more than its degree bound.

At \(w=1\) the exact base/first-jet ranks are 59 and 62. The two triples and their normalized second-kind quotients are:
\[
\begin{array}{c|rrr|rrr|rr}
p & \multicolumn{3}{c|}{\eta_6} & \multicolumn{3}{c|}{D_w\eta_6} & \multicolumn{2}{c}{\mathrm{normalized}}\\
1000003&65616&3766&537487&39003&992470&478487&711977&854857\\
1000033&63477&150319&747425&373992&634084&209132&15728&434145
\end{array}
\]
The cubic \(j\) derivatives are nonzero at both primes (836578, 838411). The full primary common paths and actual secondary tail separation are exact on the entire effective width interval. Two single endpoint exchanges with distinct ramification labels generate the nonzero compact cycle modulo twice the compact lattice, as in the [compensated ten-loop proof](../physical_ten_loop_obstruction/compensating_return_full_fixed_source_fiber.md). Dividing by the nonzero algebraic residue and differentiating eliminates puncture periods and gives a non-Liouvillian compact period of the certified normalized class. This fixed rational anchor is an independent check on the general topological residue argument, not its extrapolation.

The [whole-range contour checker](verify_n14_compensating_return_cubic_geometry.py) and [original-current checker](verify_n14_compensating_return_original_current.py) take no arguments and use Python, SymPy and the repository code/ directory on PYTHONPATH. The latter works directly on all original incidence columns, including positive examples with mean less than the source reference, and checks exact fixed divergence, old return current, midpoint factors, determinant and full signed fourteen-mark Hafnian normalization at three means. Run the [relative-jet certificate](verify_n14_compensating_return_relative_jet.py) with prime arguments 1000003 and 1000033 in separate runs. No claim about removing the last width condition or the final moving cutoff follows.
