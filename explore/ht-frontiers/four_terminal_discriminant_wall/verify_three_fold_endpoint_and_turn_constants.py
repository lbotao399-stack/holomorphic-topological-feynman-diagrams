from fractions import Fraction as Q
assert Q('.8543')**2*Q('10.959')<8<Q('.8547')**2*Q('10.957')
assert Q('.44286')*Q('2.2580')<1<Q('.44291')*Q('2.2579')
print('turn full-width coefficient in (.8543,.8547); endpoint inverse slope in (.44286,.44291)')

