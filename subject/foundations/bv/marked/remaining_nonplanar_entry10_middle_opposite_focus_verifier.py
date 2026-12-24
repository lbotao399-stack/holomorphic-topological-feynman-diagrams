from fractions import Fraction as F
import math
J=30
h=sum((F(2,(2*i+1)*3**(2*i+1)) for i in range(J+1)),F(0))+F(2,(2*J+3)*3**(2*J+3))/F(8,9)
data=[('0p','256/8505 -640/6237 420512/2338875 -2924032/16372125 6315808/63669375 1546288/22920975 -790934528/1719073125 2324560592/2101089375 -9780951392588/4368164810625',4,198*110*(72*h-F(1619,36))),('p0','0 128/4455 -3856/31185 60608/155925 -229088/467775 55168/121275 -8572496/21223125 538532144/1719073125 -83168548/468838125',2,198*31*(56*h-F(3115,108)))]
def cv(q,t):return math.nextafter(float(q),t)
for mode,text,rad,M in data:
 vals=list(map(F,text.split()));N=len(vals)-1
 for r in (F(1,32),F(1,16),F(1,8)):
  pre=sum((c*r**(k+rad+1)/F(32*(k+rad+1)) for k,c in enumerate(vals)),F(0))
  tail=M/32*r**(rad+1)*(3*r)**(N+1)/(N+rad+2)/(1-3*r)
  print(mode,N,r,'prefix',float(pre),'tail',cv(tail,math.inf),'box',cv(pre-tail,-math.inf),cv(pre+tail,math.inf))
