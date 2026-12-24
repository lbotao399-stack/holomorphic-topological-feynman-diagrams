# Native-only exact [12,14] candidate, frozen not run

This is a freshly certified-or-unresolved source strip, not an
extrapolation from λ≤12. The exact testing method is the native
activating-branch criterion in PROOF-criterion.md, then the audited
confluent TP3 transfer. No physical p grid or DG anchor is involved.
Every directed leaf requires V>0 or C=V'B−VB'<0; the two endpoint
V signs are checked on every source box. In particular C is not
assumed negative globally. Physical log-curvature near X=0 can have
the other sign; V>0 is precisely the descending-in-y branch
where it is irrelevant. The [10,12] receipt actually used both gates,
which is the structural benefit over enforcing global log-concavity.

Retain native modes j≤48. For every j, authenticate the positive
Catalan row via independent signed finite differences; the quotient
divisibility and nonnegative quotient Bernstein row are checked.
New highest ambient N=99, common degree 98 for V,V',B,B' and 196
for retained C_r. Same directed integer Bernstein antidiagonal.
The first omitted coefficient needed for the native guard is bounded
by 14^98*102^5/98!, subsequent ratio
≤196/(99*100)*(104/102)^5<1/40, total <1e−9, using the analytically
proved (N+1)^5 absolute per-mode envelope. For C use the independent
tail bound τA_r+2τ² rather than interpreting omitted infinite modes
as finite Bernstein coefficients. All nonlinear effects are propagated
before testing a sign.

Whole λ interval [12,14] initially split into 128 rational source
boxes and adaptively bisect X only, depth≤9/4096 visits. First
nonpass stops. Resource caps are 25+1s/512MiB. No execution until Go.
Fresh stdout/stderr log, manifest first:
  (ulimit -v 524288; timeout -k 1s 25s python3 -IB check.py)
A failure may be computational or interval looseness and never
asserts a real extra critical point by itself.
