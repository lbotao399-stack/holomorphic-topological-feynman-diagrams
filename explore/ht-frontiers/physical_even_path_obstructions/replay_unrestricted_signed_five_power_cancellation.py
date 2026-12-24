"""Verify exact D^5 divisibility at two fixed ten-loop modular fibres."""
from pathlib import Path
from runpy import run_path

d=run_path(str(Path(__file__).with_name("replay_unrestricted_widths_n10.py")))
p,a,b=d["P"],d["a0"],d["d0"]
z=d["z"][:]
quotients={
    1000003: [266450,83137,423000,906899,179727,386670,474586,353202],
    1000033: [131856,706913,344806,798697,644118,350241,266094,757],
}
slopes={1000003:161302,1000033:985332}
root=-a*pow(b,-1,p)%p
def divlin(c):
    c=c[:]
    q=[0]*(len(c)-1)
    for i in range(len(c)-1,0,-1):
        q[i-1]=c[i]*pow(b,-1,p)%p
        c[i-1]=(c[i-1]-q[i-1]*a)%p
    assert c[0]%p==0
    return q
for _ in range(4):
    z=divlin(z)
assert z==quotients[p]
assert sum(c*pow(root,i,p) for i,c in enumerate(z))%p==0
slope=sum(i*c*pow(root,i-1,p) for i,c in enumerate(z) if i)%p
assert slope==slopes[p] and slope
six=divlin(z)
assert len(six)==7 and six[-1]
print("exactly order five in the characteristic-zero fixture:",p,slope)
