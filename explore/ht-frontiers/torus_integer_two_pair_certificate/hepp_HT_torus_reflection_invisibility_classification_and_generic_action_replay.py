
import sympy as s
n,j,A,B=s.symbols('n j A B')
def P(n,j,A,B):
 return 15*A**3*j-(6*j+15*n)*A*A*B+(-9*j+6*n)*A*B*B+9*n*B**3+A*(19*j**3-10*j*j*n-61*j*n*n+52*n**3)+B*(33*j*j*n-42*j*n*n+9*n**3)
N=s.factor(P(n,j,A,B)+P(j,n,B,A))
assert s.expand(s.rem(N,A*A-B*B+n*n-j*j,A)-52*(A+B)*(j-n)**2*(j+n))==0
print('equal-norm unmatched Watson identity verified')
