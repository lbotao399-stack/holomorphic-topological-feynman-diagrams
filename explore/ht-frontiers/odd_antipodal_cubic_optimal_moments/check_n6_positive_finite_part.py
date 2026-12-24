from fractions import Fraction as Q
P=1<<80
a=P
S=0
for j in range(4096):
    S+=(a+4*j)//(4*j+1)
    a=(a*(2*j+1)+2*j+1)//(2*j+2)
assert S==1579607756377904538744247
assert Q(S,P)<Q(13067,10000)
assert 4*3*4095*Q(46,10000)**2>1
assert Q(13067+46,10000)<Q(164,125)
assert 256*Q(164,125)**4/Q(157,50)**2<Q(2400,31)
print("PASS exact gamma bound for positive N6 finite part")
