"""Conservative exact upper-ledger recomposition with the published chord inputs."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from sys import argv

here=Path(__file__).parent
chord=Path(argv[1])
assert sha256((here/"GLOBAL_K1_WEIGHTED_ANGLE.md").read_bytes()).hexdigest()==(
    "1dfaf9969a6fcbf70cdef08673266a286437b34bd638c003b1710b6f9f881c72")
assert sha256(chord.read_bytes()).hexdigest()==(
    "d991054cf660231eed16da1dffc18fe2e3c3bbc3a076fb37773718f499537e75")
d=run_path(str(chord),run_name="positive_high_modes")
B,gains,sc,X=(d[k] for k in ("B","gains","scale","X"))
M=256
assert len(gains)==M-3
high=[B(k,F(0))-gains[k-3] for k in range(3,M)]
assert all(h>0 for h in high)
far=sc*X/40*(F(M+1)/(M-F(1,2)))**5/(M-1)**2
higher=sum(high)+far
assert F(".0024517274")<higher<F(".0024517275")
floor2=F(".0014197")*F(".8053")/F(".817")
rho=F(".82261")
s2=(1-rho)*floor2
sall=(1-rho)*(floor2+higher)
pre=F(".007138")
assert 0<pre-s2<F(".006890")
assert 0<pre-sall<F(".006455")
print("k2, k3-and-up savings:",float(s2),float((1-rho)*higher))
print("k2-only, full-positive transfer upper diagnostics:",float(pre-s2),float(pre-sall))
