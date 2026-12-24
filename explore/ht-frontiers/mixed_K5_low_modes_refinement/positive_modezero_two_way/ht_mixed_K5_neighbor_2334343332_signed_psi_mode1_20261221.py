"""Actual neighboring label after a strict completed-position spoke shift."""
from pathlib import Path
from hashlib import sha256
p=Path(__file__).resolve().parent/'ht_mixed_K5_mode1_finite_signed_psi_exact_benchmark_20261221.py'
b=p.read_bytes()
assert sha256(b).hexdigest()=='0697b55da10dfaffef0e61227afde2a4b5a493d002c910f89eae1438cd035924'
s=b.decode()
ed={
 ' e=(0 if sign>0 else 3)+2':' e=(0 if sign>0 else 3)+2+sign',
 ' return common*Kxy*zxy*(gx*gy*cx*cy)*':' return qx*common*Kxy*zxy*(gx*gy*cx*cy)*',
 "'Fx*Fy*ex*ey*j1bound(ey*ey,24)'":"'qx*Fx*Fy*ex*ey*j1bound(ey*ey,24)/ep'",
 "'mode one signed longitudinal'":"'2334343332 J/4 mode one signed longitudinal'",
}
for u,v in ed.items():
 assert s.count(u)==1
 s=s.replace(u,v)
exec(compile(s,str(p),'exec'),globals())
