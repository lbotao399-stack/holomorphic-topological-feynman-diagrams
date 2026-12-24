#!/usr/bin/env python3
from fractions import Fraction as F
zlo,zhi=map(F,['.003885','.003962'])
alo,ahi=map(F,['.01104961','.01370274'])
blo,bhi=map(F,['.03251816','.10453913'])
klo,khi=map(F,['6.26','8.33'])
L=alo**2+2*zlo*blo-6*zhi**2*ahi*khi-210*zhi**3
U=ahi**2+2*zhi*bhi-6*zlo**2*alo*klo+210*zhi**3
assert F('.00035')<L<=U<F('.00103')
print('PASS exact lower slope second coefficient',L,U)
