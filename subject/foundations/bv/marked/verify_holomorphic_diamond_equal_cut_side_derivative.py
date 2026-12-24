import mpmath as m
m.mp.dps=32
L=1/m.sqrt(2)
central=m.quad(lambda U:m.quad(lambda V:4*U**2*(1-2*U*U)*(1-2*V*V)/(1+U*U+V*V)**m.mpf("3.5"),[0,L]),[0,L])
def get_side(which):
    def sector(t,swapped):
        ct=m.cos(t); st=m.sin(t)
        c,s=(st,ct) if swapped else (ct,st)
        w=c*c if which=="same" else s*s
        return m.quad(lambda r:4*c*c*w*(1-2*r*r*s*s)*r*(m.mpf(2)/3/(1+r*r)**m.mpf("1.5")-m.mpf(2)/5/(1+r*r)**m.mpf("2.5")),[0,L/ct])
    return sum(m.quad(lambda t:sector(t,b),[0,m.pi/4]) for b in (False,True))
same=get_side("same")
other=get_side("other")
total=central+2*same+2*other
assert abs(total-2*m.pi/15)<m.mpf("1e-29")
for name,val in (("central",central),("each of two same-path side marks",same),("each of two other-path side marks",other),("all five",total),("side-first coefficient",2*m.pi/15)):
    print(name+":",m.nstr(val,30))
