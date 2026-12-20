# Isolating a pure new W19 direction with complete graph periods

Use the strict \(q=6\) position normalization of period_q6_ten_star_top_four.md. There are three hubs \(0,1,z\) and ten independent leaves. In both graphs add only the anchor edge \(01\) of position power 2; both moving hub edges are absent. The fixed edge is at unit distance and its Gamma factor is \(\Gamma(2)=1\). For \(G_z\) all leaf triples are \((1,1,5)\), in the order \(0,1,z\); for \(G_0\) all are \((5,1,1)\). These are distinct graphs: in \(G_z\) the heavy hub is disjoint from the fixed hub edge, whereas in \(G_0\) the heavy hub is incident to it. Both have total position power \(72\). For a proper induced subset with all three hubs and \(k<10\) leaves, the internal power is \(7k+2<6(k+2)\). With two hubs it is at most \(6k+2<6(k+1)\); with one hub it is at most \(5k<6k\). With no hubs it is zero. Thus these are complete strict convergent graph integrals.

Write \(G_9\) for the already certified q6 nine-star graph with every leaf triple \((1,1,5)\) and all three unit hub edges. It has no contribution above weight 19; at weight 19 it is \(-M_9[1]/5443200\), equivalently \(-E_9/403200\). The following table is the complete high band for the new graphs, not an ordinary projection:
\[
\begin{array}{c|c|c|l}
 &W21&W20&W19\\\hline
G_z&0&\dfrac{36765312500}{38505132923878569324519}B(10,1)&0\\[3pt]
G_0&0&\dfrac{1}{2169720}B(10,1)&
-\dfrac{25047940468163}{1142415889728422400} A_8[I_2]
+\dfrac{25047940468163}{15422614511333702400}M_9[1].
\end{array}
\]
In particular \(G_z\)'s weight-19 zero is a harmonic cancellation among three exact ordinary cells. For \(G_0\) the complete weight-19 band has the same three cell types, with coefficients that do not satisfy that cancellation. The earlier all-even fixed-edge Legendre theorem independently recovers \(G_z\)'s W20. Its \(G_0\) counterpart is independently recovered by the local beta residue code using the permuted star recurrence.

The W20 coefficient ratio computed in the indicated graph order is
\[
x=\frac{[G_0]_{20}/B(10,1)}{[G_z]_{20}/B(10,1)}
=\frac{34783317907749385117}{72060012500000}.
\]
Then \(G_0-xG_z\) has exactly zero W20, regardless of the unknown arithmetic decomposition of \(B(10,1)\), and the same W19 as \(G_0\). To also eliminate \(M_9[1]\), use \(y=25047940468163/2833372742382\); then
\[
G_0 - xG_z + yG_9
= -\frac{25047940468163}{1142415889728422400} A_8[I_2]
   +(\text{strictly lower homogeneous weights}).
\]
This is a rational combination of complete scalar graph periods with a specified leading filtered component, not an equality of the complete scalar to one homogeneous period. It does not require evaluating \(B(10,1)\), and it makes no assertion of algebraic independence or of numerical independence among the ungraded complete scalar graph values. Its leading direction is distinct modulo products and ζ(19) from the leading \(G_9\) direction by the independently checked [small-asset modular coaction determinant](period_q6_ten_star_weight19_two_coactions.md).

Replay period_q6_fixed_anchor_weight19_isolation_plane_replay.py separately with arguments 'moving' and 'anchor'. It asserts every strict induced cut, the 19–21 band, pre-harmonic ordinary cells and diagonal coefficients. The hard grade cutoff 18 suffices by the fixed-offset theorem; no lower components are asserted. The separate compact period_q6_fixed_anchor_weight19_isolation_harmonic_replay.py takes the pinned cell rows, runs the already validated harmonic reducer and checks the ratios and cancellation independently in \(\mathbb Q\).