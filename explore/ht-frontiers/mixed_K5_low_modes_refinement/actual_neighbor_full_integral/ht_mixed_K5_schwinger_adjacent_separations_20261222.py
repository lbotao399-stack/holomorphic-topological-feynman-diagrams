from fractions import Fraction as F
p,P=map(F,['3.141592653589793','3.141592653589794'])
s=F('1.772453850905515')
assert s*s<p
B,M,A,E=map(F,['.565838237718020','1.013429283405181881',
             '1.324806965306444191','1.122844514092870'])
G=2*F('.155688840950631155')
q=F('.665')
assert A/B<2/q-q
ratios=[q*p/2,2*(1+G/M),4*E/(P*A)]
gaps=[(ratios[0]-1)*4*p*s*B/3,
      4*p*p*s*(q*B+2*G)/6,
      4*p*s*(4*E-P*A)/3]
for r,lower in zip(ratios,map(F,['1.04457','2.61450','1.07913'])): assert r>lower
for g,lower in zip(gaps,map(F,['.18728','11.65105','2.44541'])): assert g>lower
print('strict original adjacent ratios > 1.04457, 2.61450, 1.07913')
print('strict original adjacent differences > .18728, 11.65105, 2.44541')
