# Frozen native compact candidate [14,16], no run

Same positive fixed-source activating-branch criterion and strict
confluent TP3 proof as [12,14], not extrapolated. Requires exact
opposite V endpoints plus whole-cell V>0 or C<0, no physical grid.

Retain authenticated j=0..54; ambient degree N≤111, common
Bernstein degree 110, retained C_r degree 220. Independent
positive Catalan/signed differences remain mandatory; truncated
quotient and nonnegative modal coefficients checked. First
omitted native envelope ≤16^110*114^5/110!, ratio
≤256/(111*112)*(116/114)^5<1/40, hence absolute tail τ<1e−9.
The omitted signed C is separately bounded by τ A_r+2τ², no
finite-degree assumption on infinite tail. Bernstein product
antidiagonal weights and denominators are precomputed once,
integer-identical to the previous on-demand weights; acceptance
conditions and outward rounding are unchanged.

128 closed source cells; X depth≤9/4096 visits; first nonpass
stops. Larger authenticated degree may dominate 25+1s/512MiB.
No outcome is guaranteed and no execution before Go. With
fresh log and manifest check the agreed command is
 (ulimit -v 524288; timeout -k 1s 25s python3 -IB check.py)
