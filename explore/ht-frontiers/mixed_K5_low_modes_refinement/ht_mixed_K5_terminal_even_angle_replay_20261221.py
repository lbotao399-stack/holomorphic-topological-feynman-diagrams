from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from sys import argv
p=Path(__file__).parent/'ht_mixed_K5_finite_spare_integer_replay_20261221.py'
parent=p.read_bytes()
assert sha256(parent).hexdigest()=='375223870bc6a8f52dd7ae19047d360b813faee338c20366f0c889aad4ed4400'
raw=parent.decode().split('for h,eta,d,elo in')[0]
exec(raw)
original=upper
def one(s,t):
    global raw
    assert raw.count(s)==1
    raw=raw.replace(s,t)
one("B=Q('.01364105648458025')","B=Q('.013575737059226562')")
one("    slope=(expCap(3*d/(16*eta))**8/(1-d)-1)/d\n    tilt=1+slope*h/(pi*root(kappa))",
    "    U=3/(2*eta)+1/(1-d)\n    V=9/(2*eta**2)+1/(1-d)+1/(1-d)**2\n    M2=expCap(U*d/8)**8*(U*U+V)\n    tilt=1+M2*h*h/(6*kappa)")
one("    flank=pref*fourth(Q('1/2'))", 
    "    ann_weight=pref*kw*(2/pi)*fourth(ca,5)*fourth(1/ka,5)*c5*2*s2*fourth(4/ka,3)*h**4/(6*d**3)\n    ann=ann_weight if ann_weight.h<ann.h else ann\n    flank=pref*fourth(Q('1/2'))")
one("    return sum((low,main,ann,flank,opp),Q(0))",
    "    return (low,main,ann,flank,opp)")
exec(raw)
a0=F('.000255664'); b0=F('.00019175'); pi_hi=F('3.141592653589794')
p0=pi_hi/(2*64*128)
assert pi_hi/(2*48*128)<a0 and p0/(1-p0*p0/2)<b0
assert 1-(b0/a0)**2*(1-a0*a0)<F(4,9)
a,b,e=map(Q,[a0,b0,'.018'])
C=2*fourth(Q('.45'),5); P=128*root(pi)
low=P*C*2*(a*root(a)-b*root(b))/3*(e*e*(logInv(e)+Q('.5'))/s2)
K=(3/(2*e)-2+e/2-logInv(e))/s2
high=P*C*2*s2*fourth(Q(5),3)*K*(a**3-b**3)/3
band=low+high
assert show(band,True)=='0.000000443803405614'
old=original(b,Q('.014'),Q('.019'))+band
assert show(old,True)=='0.000130583773755414'
if len(argv)==2 and argv[1]=='scan':
    lst=[]
    for i in range(8,25):
        for j in range(8,37):
            e=Q(F(i,1000)); d=Q(F(j,1000))
            pieces=upper(b,e,d)
            x=sum(pieces,Q(0))+band
            lst.append((x.h,i,j))
    print(sorted(lst)[:6])
    raise SystemExit
i,j=map(int,argv[1:]) if len(argv)==3 else (14,19)
assert 4<=i<=48 and 4<=j<=64
assert F(j,1000)<=F(1,4) and b0/F(i,1000)<F(1,4)
pieces=upper(b,Q(F(i,1000)),Q(F(j,1000)))
spare=sum(pieces,Q(0))
new=spare+band
fix_public=F('20.124130058782959094')
t=F(show(new,True)); delta=F(show(old,True))-t
assert delta>0
print("eta,d",i,j)
print("pieces",[show(x,True) for x in pieces])
print("outward band",show(band,True), "spare",show(spare,True),"terminal",str(t))
print("exact terminal delta",delta)
print("public old plus replacement exact",fix_public-delta)
