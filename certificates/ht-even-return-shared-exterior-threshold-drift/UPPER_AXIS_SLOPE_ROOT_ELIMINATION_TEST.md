# Exact root-conditioned diagonal test below count 64

This is a limited diagnostic on 1/64≤t≤1/32, not a new physical
count theorem. Use the same fixed shared coefficient box and first
axis from UPPER_AXIS_SLOPE_R64.md. The accepted count cutoff 64
is unaffected.

The shared highest coefficient enters as α=A7+ERR_7_0, and its
coefficient in the diagonal root polynomial B(t,y)=F(t,y,y) is
y^7 f(t), with f the centered degree-seven moment polynomial.
For each of N=F_h, F_t, L=F_u/t and their partial derivatives in
the slope formula, evaluate diagonally *after* partial differentiation.
Its α coefficient has the form y^d q(t), with d≤7. On any actual
root of B, the following rational replacement is exact:

    Q = [ f(t) y^(7-d) Q - q(t) B ] / [ f(t) y^(7-d) ].

The numerator is constructed as a single sparse signed affine
polynomial and replay verifies both shared high coefficient variables
cancel identically before taking Bernstein controls. The denominator
is certified positive independently in each retained cell. Use four
reciprocal cells and eight y cells per tube, with rigorous positive
and negative tube endpoints and only strict no-root pruning.

This tests dependence loss from the high root coefficient. It does
not assume a sign after taking products of different root-conditioned
quotients, and a signed interval straddle is not a physical reversal.

Replay: python upper_axis_slope_rootelim.py axis_exterior_portable.json.

Result on 1/64≤t≤1/32: the exact interval has strictly positive lower
sign, with outward bounds 82<S_t<167. The earlier unconditioned
four-by-eight range straddled zero. Combining this slab with the
previous certificates extends 5 < r(r+1)(S_r−S_(r+1)) < 333
to every integer r≥32. At the shared endpoint the new y tube and
the old r≥64 tube both contain the same unique downward axis root
(as identified by the all-count axis theorem), or equivalently their
overlap and the common strict crossing sign suffice for gluing.

The same four-by-eight exact calculation on the next slab
1/32≤t≤1/16 gives 53<S_t<215. Thus r≥16 is the combined certified
scope and the original adjacent bounds remain valid. The next
slab 1/16≤t≤1/8 still straddles after root elimination (outward
diagnostic range −46 to 340). Products and divisions of different
root-conditioned derivative quantities still lose correlations,
so this is a methodological obstruction, not an assertion that
the actual slope increases on any part of that slab.
