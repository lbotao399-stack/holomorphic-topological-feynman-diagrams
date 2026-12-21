from fractions import Fraction as F

log_lower=F(69,100)
z=F(1,3)
assert 2*(z+z**3/3)>log_lower
log_upper=F(694,1000)
assert 2*sum((z**(2*k+1)/(2*k+1) for k in range(8)),F())+2*z**17/(17*(1-z*z))<log_upper
assert F('1.773')**2>F('3.141592653589794')
assert F(16,35)+F(2,3)*(F(16,27)+F(2,5)+F(1,4))<F(13,10)
Lt=F(13,10)/2+F(11,15)/8
assert Lt==F(89,120)
L=F('.002343')+Lt
R=F(32,45)-F(27,80)*log_lower
c=L/18+R/24-F(4,135)*(4*log_lower-1)-F(8,405)
f=c+F('1.773')*F('.0057041')
assert c==F(-6895277,648000000)
assert f==F(-427267117,810000000000)
assert f<c+F('.011') and c<0 and f<0
print("mode0 times sqrt(pi) upper:", c)
print("full times sqrt(pi) upper:", f)
