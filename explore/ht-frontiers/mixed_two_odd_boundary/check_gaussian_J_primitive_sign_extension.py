from fractions import Fraction as F
assert 2*F(27,8)/3==F(9,4)
assert -F(1,10)+F(1,4)*F(1,10)+F(9,4)*F(1,100)==-F(21,400)<-F(1,20)
assert -(F(1,1000)-F(1,8000))/1200==-F(7,9600000)
print("PASS: exact signed primitive and partial-integral constants")