# Compact exact replay of the physical orthogonal-linear coefficient

The replay starts from pinned exact integer and rational mode data, not from floating-point quadrature. It requires Python 3 and SymPy. It does not regenerate the 2,614,040-state Wick archive; the packed-state SHA and six independent point evaluations are included in the receipt to identify that earlier step.

From this directory, run:

```sh
replay_dir=$(mktemp -d)
python - "$replay_dir" <<'PY'
import json, re, sys
from pathlib import Path
root = Path(sys.argv[1])
bundle = json.loads(Path("hepp_w5_orthogonal_linear_simpson_replay_inputs.json").read_text())
allowed = {
    "projectors-simpson.log", "direct-double.json", "w4-linear.log",
    "w4-simpson-independent.log", "final-linear.json",
    "final-linear-direct.json", "global-signatures.json",
}
for name, data in bundle["stored_text_files"].items():
    assert name in allowed or re.fullmatch(
        r"by-node/(exact_modes|numerator_first_derivatives)-[0-9]+\.json", name
    )
    path = root / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(data)
PY
python hepp_w5_orthogonal_linear_simpson_compact_crt.py "$replay_dir" \
  --sha256 d80fc622a3e8e84a41ad43fa3f002d835c8184aee5ff0afbe853fc08603094ea
```

CRT on the pole Taylor data and interpolation on 22 modal nodes recover the numerator with SHA-256 `b6f997faa7f2eda263d097bcab8c5526164dc0948570687879b05d34eff43306`. The exact withheld modes are 22, 23 and 24. The (y)-coordinate and independent (n)-coordinate rational sums agree, and the physical W4 and W5 combination gives `(-2846533/415800, 8988433/59875200, 64927/1182720)` in the `(pi^3,pi^5,pi^7)` basis.

See the [full source plane](hepp_w5_full_source_plane_exact_physical.md), [exact coefficients](hepp_w5_full_source_plane_coefficients.json), [real level-set classification](hepp_w5_physical_critical_level_topology.md), and [zero level figure](../../../figures/ht-six-loop-exact-source-plane.svg).
