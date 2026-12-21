from fractions import Fraction as F
def f(s):return F(str(s))
def p(l,h):return (f(l),f(h))
def sm(*A):return (sum(z[0] for z in A), sum(z[1] for z in A))
def scale(I,c):return tuple(c*x for x in I)
def tail(I,x):return (I[0]-f(x),I[1]+f(x))
def expect(I,E):
 assert E[0]<=I[0]<=I[1]<=E[1],(I,E)
# Disjoint high and low sub-squares plus the two ordered cross physical orientations.
cross=sm(tail(p("0.0000617248551637224","0.0000617917719674374"),"0.000003089085925251"),
         tail(p("0.0000883375829062805","0.0000884169999051559"),"0.0000004209629083705"))
expect(cross,p("0.0001465523892363813","0.0001537188207062150"))
far=sm(tail(scale(p("0.000005057341837236398","0.000005298920070162920"),4),"0.00004044339686281"),
       tail(scale(p("0.000006000221610951121","0.000006285087541727898"),4),"0.000007419104271633"))
expect(far,p("-0.0000036322473416930","0.0000941985315820064"))
near_u=sm(p("0.00003035531707590490","0.00003200998799475876"),
          p("0.00005051198277746660","0.00005060929981268320"))
near_v=sm(p("0.00003375338921139570","0.00003553467194552975"),
          p("0.00005847125981474575","0.00005856865271839110"))
expect(near_u,p("0.0000808672998533714","0.0000826192878074422"))
expect(near_v,p("0.0000922246490261413","0.0000941033246639211"))
near=sm(tail(near_u,"0.000007904440479601"),tail(near_v,"0.000001825361699692"))
expect(near,p("0.0001633621467002195","0.0001864524146506564"))
square=sm(cross,far,near)
expect(square,p("0.0003062822885948","0.0004343697669390"))
covered=sm(square,p("0.00033317853","0.00103299223"))
expect(covered,p("0.00063946081","0.00146736200"))
assert square[0]>0
print("cross, far, near valid; exact signed square",*(float(x) for x in square))
print("covered subtotal valid; no collision-tube delta inserted")
