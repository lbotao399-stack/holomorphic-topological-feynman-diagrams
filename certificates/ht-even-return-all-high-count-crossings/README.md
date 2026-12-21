# Minimal portable exact certificate for the count-60,000 onset

Requires Python standard library only. No external repository, array, moment data, network or absolute path is consulted by the executable. Run:

    sha256sum -c SHA256SUMS
    PYTHONDONTWRITEBYTECODE=1 python3 check.py | cmp witness.log -

The 6.8 KB JSON stores only active rational primitive boxes and exact signed affine coefficient maps of the accepted common-amplitude model. It is not a box of eight uncorrelated output coefficients. Each name denotes the same variable in every coefficient, including T0, T1, O5 and the A/B limiting/first-jet primitives and corrected finite-count references. The portable Bernstein transform carries those shared coefficients exactly until evaluating the interval sign.

The checker pins the exact input JSON, accepted first correction transcript, accepted second-order proof and transcript. These small immutable receipts are included; the definite integration underlying them is not duplicated here. The portable result is downstream of those accepted scalar inputs and the phase theorem. Upstream cold reconstruction is through the scalar all-even driver using pinned previously integrated boxes; export consists of the signed c_k(t) coefficient maps after J=O5+4824 T1/15625 and dyadic-widened primitive boxes at 96 bits. The exported JSON has an explicit source normalization field. Floating-point numbers in witness.log are diagnostics only and no sign uses them.

This is not an alternate quadrature or an estimate of the minimum onset.
