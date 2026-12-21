# Two simple roots on a finite physical four-terminal collar

For the corrected, separated four-terminal source, \(11/10\le b\le6/5\) and \(0<t\le1/50\) imply exactly two real phase zeros, both positive and simple. One is below phase 12 and one above it. This is a statement about the physical source, not just the angular numerator or a zero-pin limit. It does not fill the gap to the moving-pin wedge near \(b=1\).

The proof concatenates the lower and upper adjacent signed-density certificates at \(b=9/8\). The exact source check gives a negative value at phase zero and a positive value at phase 12, in its positive normalization. Negative tails and strict concavity of the normalized phase profile then fix the real-root count. See LOWER_BAND.md and UPPER_BAND.md for the scope and earlier inputs.

Replay with Python 3, SymPy, and NumPy: `mkdir -p receipts && bash run.sh`. The density replays independently regenerate the source, then partition the initial boxes by their list indices modulo 6 (upper) or 8 (lower). No box or shared endpoint is dropped. Slicing the box list does not affect the exact local arithmetic. Logged floating values are diagnostics, not the sign decision.
