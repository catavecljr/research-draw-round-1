"""All ordered allocations on Fan's five sites. Integer arithmetic only."""
from itertools import product
from math import comb
from pathlib import Path
from functools import cache
import csv,json
out=Path(__file__).resolve().parents[1]/'results'
out.mkdir(exist_ok=True)
def mul(a,b):
    i,j,k=a;u,v,w=b
    return i*u,i*v+j*u,i*w+j*v+k*u
def add(a,b):
    return tuple(x+y for x,y in zip(a,b))
def shift(a):return (0,a[0],a[1])
@cache
def power(b,t):return tuple(comb(t,i)*b**max(0,t-i) for i in range(3))
@cache
def arm(a,b):
    W=add(mul(power(1,1),power(2,a)),power(1,a))
    H0=mul(power(2,b),add(power(1,a+1),shift(power(2,a+1))))
    return add(H0,mul(power(1,b),W)),H0
@cache
def centre(c):return add(power(1,c),shift(power(2,c)))
def top(a,b,c,d,e):
    L,L0=arm(a,b);R,R0=arm(e,d)
    return add(mul(centre(c),mul(L,R)),mul(power(2,c),mul(L0,R0)))
def allocations(s,n=5):
    if n==1:yield (s,);return
    for a in range(s+1):
        for row in allocations(s-a,n-1):yield (a,)+row
def gap(t):
    x,y,z=t
    return y*y-x*z
def scan():
    with (out/'summary.csv').open('w',newline='') as f,(out/'failures.csv').open('w',newline='') as g:
        w=csv.writer(f);v=csv.writer(g)
        w.writerow('order cases negative zero min_gap argmin'.split())
        v.writerow('a b c d e order top second third gap'.split())
        for s in range(37):
            cnt=bad=zero=0;best=None
            for A in allocations(s):
                t=top(*A);h=gap(t);cnt+=1
                if best is None or h<best[0]:best=(h,A)
                if h<0:
                    bad+=1;v.writerow([*A,10+2*s,*t,h])
                if not h:zero+=1
            assert cnt==comb(s+4,4)
            r=[10+2*s,cnt,bad,zero,best[0],' '.join(map(str,best[1]))]
            w.writerow(r)
            if s>=27:print(r)
if __name__=='__main__':scan()
