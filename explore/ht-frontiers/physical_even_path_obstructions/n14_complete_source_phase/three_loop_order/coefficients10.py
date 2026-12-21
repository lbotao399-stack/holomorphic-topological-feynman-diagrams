from fractions import Fraction as F
import json,sys
O=json.load(open(sys.argv[1])); u=F(1,1<<53)
M=F(4096)*u/(1-F(4096)*u)*6**4
for R,L,rho,n in [(23,45,F(4,3),74),(27,39,F(21,16),79),(27,39,F(21,16),79),(35,29,F(51,40),90)]:
 e=(rho+1/rho-2)/4;eta=(1-e*(R-1))/(1+e*(R+1))
 M+=F(8,3)*L*6**3*eta**(-16)*rho**(1-2*n)/(rho-1)
C=[]
for k,(z,cap) in enumerate(zip(O['ordered_center_dyadics'],O['ordered_envelope_caps'],strict=True)):
 e=M*F(*map(int,cap))+F(1,10**100)
 C.append([str((F(z)-e)/1000**k),str((F(z)+e)/1000**k)])
print(json.dumps({'coefficients':C}))
