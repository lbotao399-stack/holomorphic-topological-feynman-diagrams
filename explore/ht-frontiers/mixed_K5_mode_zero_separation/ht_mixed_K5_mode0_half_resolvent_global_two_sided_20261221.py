from fractions import Fraction as Q
a=Q(3,2); l=Q(203,500); pi=Q(22,7)
expected={
  (512,0): (Q(66241633,33554432000),Q('.001975')),
  (512,1): (Q(28691339,8388608000),Q('.003421')),
  (1024,0): (Q(107057401,268435456000),Q('.000399')),
  (1024,1): (Q(48584723,67108864000),Q('.000724')),
}
for m in (512,1024):
    ell=Q(7,10)*(m.bit_length()-1)-1
    M=(Q(1,2)+ell)/a+(1+l+ell)/(2*a*a)
    N=1/a+1/(2*a*a)
    C=196*(3*pi**2/8)*3*l/m**2
    for j,(mk,w2,w1) in enumerate([(Q(1,3),Q(3,4),Q(1,2)),(Q(2,3),1,1)]):
        val=mk*C+196*2*(2*Q(5,4)*M*w2+pi**2/6*N*w1)/Q(m,3)**3
        exact, cap=expected[m,j]
        assert val==exact and val<cap
        print(m,'upper' if j else 'lower',val,cap)
