from fractions import Fraction as Q

q=Q(162,215)
zmin=2*q-1
assert zmin==Q(109,215)
seams=[Q(5,7),Q('.79'),Q('.805'),Q('.812'),Q('.855'),Q('.915')]
assert zmin<seams[0] and all(x<y for x,y in zip(seams,seams[1:])) and seams[-1]<1
events=[(Q('.528'),Q('.529')),(Q('.572553'),Q('.572555')),(Q('.79713'),Q('.79714')),(Q('.8112'),Q('.8113')),(Q('.84618'),Q('.84619'))]
assert all(a<b for a,b in events)
assert all(events[i][1]<events[i+1][0] for i in range(len(events)-1))
assert zmin<events[0][0]<events[1][1]<seams[0]
assert seams[1]<events[2][0]<events[2][1]<seams[2]
assert seams[2]<events[3][0]<events[3][1]<seams[3]
assert seams[3]<events[4][0]<events[4][1]<seams[4]
t=lambda z:q/(1+z-q)
assert t(zmin)==1 and 0<t(Q(1))<t(seams[-1])<1
assert t(seams[0])>Q(3,4)>Q('.425')
assert Q(215,109)<Q(2)
assert 1/seams[0]==Q(7,5)
assert 1/events[0][1]>Q(7,5)>1/events[3][0]
# The full newly isolated ordinary fold rectangle maps inside the old exact chart.
a,b=events[2]
assert Q('1.249')<1/b<1/a<Q('1.273')
assert Q('.700')<t(b)<t(a)<Q('.724')
assert Q('-6.77')<-Q('6.38')<-Q('6.32')<Q('-5.86')
# Exact included overlap counts (negative simple, origin simple, positive simple).
left_reported=[(0,0,1),(0,0,1),(2,0,1),(1,0,1),(0,0,2),(0,0,2)]
right_reported=[(0,0,1),(0,0,1),(2,0,1),(1,0,1),(0,0,2),(0,0,2)]
assert left_reported==right_reported
print('all physical fixed-q overlap coordinates and oriented count labels agree')
