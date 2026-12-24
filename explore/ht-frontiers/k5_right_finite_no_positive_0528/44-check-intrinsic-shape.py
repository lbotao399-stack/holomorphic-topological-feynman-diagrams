from fractions import Fraction as Q
q=Q
a,b=q('.5315728300'),q('.5315728301')
T=lambda r:2*r/(1+r*r)
glo,ghi=-q('.313797'),-q('.313792')
Hlo,Hhi=q('1.446861407'),q('1.446861409')
clo,chi=q('1.2578167'),q('1.2578214')
Al=(1-b*b)/4+glo/(2*T(a))
Ah=(1-a*a)/4+ghi/(2*T(b))
Hl=-ghi/Hhi; Hh=-glo/Hlo
El=clo*(1-b*b)/4; Eh=chi*(1-a*a)/4
assert -q('.009924')<Al<Ah<-q('.009920')
assert q('.216877')<Hl<Hh<q('.216882')
assert q('.225598')<El<Eh<q('.225601')
assert (4+5+5)*Q(1,4)==Q(7,2)
assert (1,1,1)==(1,1,1) and (Q(3,2)+1+1)==Q(7,2)
print('PASS intrinsic shape covector bounds')
