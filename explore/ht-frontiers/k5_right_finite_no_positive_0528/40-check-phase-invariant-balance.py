from fractions import Fraction as Q
q=Q
Slo,Shi=q('1.58723601e-5'),q('1.58723854e-5')
Dlo,Dhi=q('1.96539e-6'),q('1.96547e-6')
jlo,jhi=Dlo/Shi,Dhi/Slo
assert q('.12382448')<jlo<jhi<q('.12382974')
assert q('.2476489')<2*jlo<2*jhi<q('.2476595')
assert q('.0306650')<2*jlo*jlo<2*jhi*jhi<q('.0306677')
assert q('2.19823')<q('3.48913e-5')/Shi<q('3.48922e-5')/Slo<q('2.19831')
assert q('.088218')<q('1.40024e-6')/Shi<q('1.40026e-6')/Slo<q('.088221')
print('PASS invariant normalized Haar balance coefficient guards')
