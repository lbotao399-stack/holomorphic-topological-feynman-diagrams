import mpmath as m
m.mp.dps=60
T=m.mpf(10)**7
qG=m.sqrt(m.pi)/2
qT=m.mpf(1)/2
jG=-qG*m.digamma(m.mpf(3)/2)/2
jT=m.mpf(1)/4
# Synthetic signed law: 3 Pareto(U scale 1) minus Pareto(U scale 2).
# Its tail 3/(1+u)-2/(2+u) has D=1 and H=2 log 2.
H=2*m.log(2)
def direct(a, F):
    split=T/(a+T)
    def f(v):
        if v<=0:return 0
        if v>=1:return T
        u=a*v/(1-v)
        return u*F(T/u)
    return m.quad(f,[0,m.mpf('.9'),split,1])
FG=lambda w:qG*m.erf(w)
FT=lambda w:w-w*w/2 if w<1 else qT
for F,q,j in [(FG,qG,jG),(FT,qT,jT)]:
 out=3*direct(1,F)-direct(2,F)-q*m.log(T)
 assert abs(out-(q*H+j))<m.mpf('2e-5')
assert abs(jG/qG-jT/qT+(3-m.euler-2*m.log(2))/2)<m.mpf('1e-50')
print('independent direct signed Pareto regulator calibration passes')
