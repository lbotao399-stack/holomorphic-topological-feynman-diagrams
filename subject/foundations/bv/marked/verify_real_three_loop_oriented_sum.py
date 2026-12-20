import mpmath as m
m.mp.dps=40
def radial(t):
    r=m.exp(t)
    v=r*r/4
    w=v/2
    H=m.gammainc(m.mpf("1.5"),0,v)/m.gamma(m.mpf("1.5"))
    DH=2*v**m.mpf("1.5")*m.exp(-v)/m.gamma(m.mpf("1.5"))
    k=(m.gammainc(m.mpf(".5"),0,w)-m.gammainc(m.mpf("1.5"),0,w)/w)/m.sqrt(m.pi)
    return k*k*(H/3+(-3*H+DH)/5)
def log_slope(t):
    return m.quad(radial,[t,t+1])
target=-m.mpf(4)/15
for t in (2,4,6,8):
    ans=log_slope(t)
    print(t,m.nstr(ans,25),m.nstr(abs(ans-target),10))
assert abs(log_slope(8)-target)<m.mpf("2e-7")
print("oriented coefficient / pi^(13/2):",m.nstr(-target/2,25))
