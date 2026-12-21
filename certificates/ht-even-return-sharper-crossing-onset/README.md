# Portable affine scalar replay for count 1700

Python standard library only; no workspace paths, network, raw arrays, moment tensors, or external executable dependencies. Run sha256sum -c SHA256SUMS, then:

    PYTHONDONTWRITEBYTECODE=1 python3 check.py | cmp witness.log -

affine_inputs.json is byte-identical to the prior count-60000 portable input. Its named accepted scalar primitives preserve the exact c_k(t) correlations. The two included second-order files pin the signed fixed-critical source coefficient. The numerical diagnostics do not drive the sign checks. This is an exact downstream certificate, not a reproduction of the integrations that generated those scalar inputs.
