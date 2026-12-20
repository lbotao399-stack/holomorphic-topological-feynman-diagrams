# Pure actual weight-17 quartic direction from two q5 graphs

Let \(G_9\) have nine independent leaves of powers \((1,1,4)\) in the order \(0,1,z\), with the single unit-position-power hub edge \(01\). Total power \(9\cdot6+1=55=5(12-1)\); all strict induced cuts follow as in the odd fixed-anchor theorem and are replayed exactly. Its W19 and W18 vanish, and its complete W17 component is
\[
\frac{9461477428261}{639905511147903000}\left(\frac{A_8[1]}{28}+A_6[XY^3-X^2Y^2]\right).
\]
The standalone filtered plane replay saves five raw ordinary cells at that weight; the diagonal output is below the certified band and is not used. The separate exact harmonic replay verifies the two-master formula directly and checks the subtraction ratio.

Let \(G_8\) be the earlier independently fully evaluated q5 eight-star graph with the two unit moving hub edges and identical leaf powers \((1,1,4)\). Its W17 leading component is \(A_8[1]/40320\). Thus the leading homogeneous component of the complete rational graph combination
\[
G_9-\frac{37845909713044}{1777515308744175}G_8
\]
is exactly \(9461477428261\,A_6[XY^3-X^2Y^2]/639905511147903000\), with no remaining \(A_8[1]\) in weight 17. The earlier exact W17 quotient certificate distinguishes this quartic ordinary master from lower products, ζ(17), and \(A_8[1]\) in the formal homogeneous quotient. This does not assert that lower components vanish or that the complete original graph periods are algebraically independent.

Replays: period_q5_fixed_anchor_weight17_isolation_plane_replay.py and period_q5_fixed_anchor_weight17_isolation_harmonic_replay.py.