import mpmath as m
m.mp.dps=32
L=1/m.sqrt(2)
def central(k):
    return m.quad(lambda u:m.quad(lambda v:4*(1-2*u*u)*(1-2*v*v)/(1+u*u+v*v)**(m.mpf('2.5')+k),[0,L]),[0,L])
def side(k):
    e=m.mpf('1.5')+k
    def inner(t,swapped):
        ct=m.cos(t); st=m.sin(t)
        c,s=(st,ct) if swapped else (ct,st)
        return m.quad(lambda r:4*c*c*(1-2*r*r*s*s)*r/(e*(1+r*r)**e),[0,L/ct])
    return sum(m.quad(lambda t:inner(t,s),[0,m.pi/4]) for s in (False,True))
for k in range(6):
    I=central(k); S=side(k); target=m.pi/(m.mpf('1.5')+k)
    assert abs(I+4*S-target)<m.mpf('1e-29')
    print(k,m.nstr(I,23),m.nstr(S,23),m.nstr(I+4*S,23))
