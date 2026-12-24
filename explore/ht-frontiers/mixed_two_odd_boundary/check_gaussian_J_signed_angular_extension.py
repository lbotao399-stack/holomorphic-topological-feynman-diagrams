from fractions import Fraction as F
assert 2*F(5,128)*F(22,7)<F(1,4)
assert -F(1,10)+F(1,4)*F(1,20)+28*F(1,400)==-F(7,400)<-F(1,60)
assert -F(1,60)*F(1,40)*F(2,3)*(F(1,8000)-F(1,64000))==-F(7,230400000)
print("PASS: new exact signed-bin and integrated bounds")