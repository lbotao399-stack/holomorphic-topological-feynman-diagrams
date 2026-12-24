from fractions import Fraction as F

def atanh_lower(x, n):
    t = (x - 1)/(x + 1)
    return 2*sum(t**(2*k+1)/(2*k+1) for k in range(n))

for x,n,bound in [(F(5),3,F(3,2)),(F(50,13),3,F(4,3)),(F(10,3),4,F(6,5))]:
    assert atanh_lower(x,n) > bound
x=F(3,10)
lower=2*(x+x*x/8+F(6,5)*(x+x*x/4+x**3/9)+F(36,25)*sum(x**n/n for n in range(1,5)))
upper=2*(sum(F(1,n**3) for n in range(1,6))+F(1,50))
assert lower>upper
assert -F(1,6)+F(1,5)>0
assert -F(3,10)+F(11,15)*F(13,50)+F(407,240)*F(13,50)**2>0
print("exact midpoint monotonicity inequalities passed")
