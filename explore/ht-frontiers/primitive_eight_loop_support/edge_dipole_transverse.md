# Exact simple transverse vanishing on all retained-edge dipoles of the 44 primitive n=8 graphs

Use the n=8 strict primitive census and modular physical checker from [the census](README.md). At the common t=(1,…,16,1) chart, let the balanced source drift be η=(1,2,…,9,-45). For each graph and each retained oriented edge e, the physical bare Pfaffian density evaluated at λ=b_e+uη has a simple zero at u=0. Constant coefficient vanishes identically in t by pinned A8 Theorem A; the coefficient of u at the given chart is exactly nonzero as certified modulo 1000003. All 44×17=748 tests pass, with the same drift. This does not assert simple vanishing after signed integration or higher-loop universality.

The modular numerator is the same sum over topological subsets (det(C_S) times Haf(C^T M^-1 C on S), with shuffle sign and holomorphic complement determinant). The drift Kirchhoff current is computed with the same reduced Laplacian inverse. Differentiate each complement's product of currents by replacing one factor at a time by its drift. Matrix determinants inverted modulo p are nonzero in every chart, hence nonzero residues of derivative imply a nonzero rational derivative, independent of the omitted positive source-independent U weight. This shows no universal second-order vanishing follows from the pointwise A8 mechanism on these graph classes; more cancellation might still occur in the integrated map.


Run `python verify_transverse.py nonbipartite.json` after generating the representatives as in the census. A separate cold replay returned `BAD [] graphs 44`.
