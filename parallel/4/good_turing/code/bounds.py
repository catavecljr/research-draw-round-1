"""Rational enclosures for the few numerical inequalities in the proof."""
from fractions import Fraction as F
from math import factorial
def exp_bounds(x):
    assert 0<x<4
    L=sum(x**i/factorial(i) for i in range(24))
    U=L+x**24/factorial(24)/(1-x/25)
    return L,U
a,b=F(1618033988,10**9),F(1618033989,10**9)
assert a*a-a-1<0<b*b-b-1
L,U=exp_bounds(a)[0],exp_bounds(b)[1]
# h'(a)/u'(a) = exp(a) * [2a-5a²/2-3a³/2+a⁴/2] / [2a-2a²]
low=L*(F(5,2)*a*a+F(3,2)*a**3-b**4/2-2*b)/(2*b*b-2*a)
high=U*(F(5,2)*b*b+F(3,2)*b**3-a**4/2-2*a)/(2*a*a-2*b)
assert F(1572,100)<low<high<F(1573,100)
print('derivative ratio enclosure',float(low),float(high))
assert (a+a*a)/U>F(83,100)
for x in (F(1),F(9,4)):
    assert (x+x*x)/exp_bounds(x)[0]<F(78,100)
assert exp_bounds(F(23,10))[1]<10
assert F(9,4)/(1-F(9,8000)) < F(23,10)
assert 4/(F(9,10)**2*exp_bounds(F(2))[0])/4+4**4/(F(9,10)**4*exp_bounds(F(1))[0]**4*4*2000)<1
assert 10000*2000**6 < 2**1000
print('constant checks PASS')
