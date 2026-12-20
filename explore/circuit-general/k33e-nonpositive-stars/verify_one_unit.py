from verify_weighted import *
def new(a,q):
    ss=[sum(a[i] for i in ids) for ids in ((0,1,4,5),(0,2,6,7))]
    if ss!=[2*q-1,2*q]:return
    if not valid(R,a,q):return
    b=[q-i for i in a]
    w=[b[1]+b[2],b[4]+b[6],b[5]+b[7]]
    h=2*q+1-b[0]-w[2]
    p=(h,w[0]-h,w[1]-h)
    b1=(b[0],b[1],b[4],b[2],b[6],q-h)
    Bb=[(p[0]-1,p[1]+1,p[2]+1),(p[0],p[1]+1,p[2]),(p[0],p[1],p[2]+1)]
    Aas=[tuple(q-x for x in b1),
         tuple(q-x+(i==1)-(i==5) for i,x in enumerate(b1)),
         tuple(q-x+(i==2)-(i==5) for i,x in enumerate(b1))]
    Bas=[(a[3],a[8],a[9],*(q-x for x in pp)) for pp in Bb]
    if any(not all(0<x<q for x in aa) or not valid(RA,aa,q) for aa in Aas):return
    if any(not all(0<x<q for x in aa) or not valid(RB,aa,q) for aa in Bas):return
    return b1,Bb,Aas,Bas

for q,expect in [(2,(0,0)),(3,(3,3)),(4,(101,90)),(5,(999,868))]:
    n=uncovered=0
    for a in powers(10,5*q,q-1):
        if new(a,q):
            n+=1
            uncovered+=all(sum(a[i] for i in row)>q for row in stars)
    assert (n,uncovered)==expect
    print("q, covered, outside previous slices:", q, n, uncovered)


q=3
a=(1,1,2,1,1,2,2,1,2,2)
_,_,AA,BB=new(a,q)
def j(e,a):
    return F(gamma(q),prod(gamma(q-i) for i in a))*tetrahedron(e,a,q)
A0,A3,A4=[j(A,t) for t in AA]
JS=[j(B,t) for t in BB]
out=F(prod(gamma(q-i) for i in a),2*gamma(q))*(
    (A3-A0+A4)*JS[0]+(A0-A3+A4)*JS[1]+(A3+A0-A4)*JS[2])
print("inner",A0,A3,A4,"outer",JS,"value",s.expand(out))

zz=s.Symbol("z3")
assert s.expand(out-(zz**2/2-zz/3+F(11,36)))==0
