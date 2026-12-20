"""Exact finite-sample bounds. All calculations except display are rational."""
from math import comb,factorial
from fractions import Fraction as F
from pathlib import Path
from itertools import product
import csv
out=Path(__file__).resolve().parents[1]/'results'
out.mkdir(exist_ok=True)
def poly(n,m,cap):
    # assignments of j labelled rows to m bins with <= cap in each
    a=[1]+[0]*n
    for _ in range(m):
        a=[sum(comb(j,i)*a[j-i] for i in range(min(j,cap)+1)) for j in range(n+1)]
    return a
def tail(n,m,cap):
    # integral and value at y=1/m of S(y)=sum C(n,j) A_j y^j(1-my)^(n-j)
    a=poly(n,m,cap)
    return sum(F(c,(n+1)*m**(j+1)) for j,c in enumerate(a)),F(a[n],m**n)
def iid(n,m,k):
    a=[1]
    for _ in range(m):
        b=[0]*(len(a)+k-1)
        for i,c in enumerate(a):
            for j in range(k):b[i+j]+=c*comb(n,j)
        a=b
    return sum(F(c,(n*m+1)*comb(n*m,j)) for j,c in enumerate(a))
def bounds(n,m,k):
    # low x: survival is at least disjoint-low survival
    lo,left=tail(n,m,k-1)
    # high x: failure is at most disjoint-high failure, equivalently
    # survival requires >= n-k+1 high entries in every column.
    a=[1]+[0]*n
    for _ in range(m):
        a=[sum(comb(j,i)*a[j-i] for i in range(n-k+1,j+1)) for j in range(n+1)]
    hi=sum(F(c,(n+1)*m**(j+1)) for j,c in enumerate(a))
    right=F(a[n],m**n)
    width=1-F(2,m)
    # On the middle interval improve the survival bound with 1-m*F_beta.
    def beta(x):
        return sum(comb(n,j)*x**j*(1-x)**(n-j) for j in range(k,n+1))
    def integral(x):
        return sum(F((j-k)*comb(n+1,j),n+1)*x**j*(1-x)**(n+1-j) for j in range(k+1,n+2))
    a=F(1,m);b=1-a
    # Any cut is valid. Locate crossover approximately, retain rational certificate.
    cut=a
    for j in range(1,101):
        x=a+width*F(j,100)
        if 1-m*beta(x)<right:break
        cut=x
    gain=max(F(0),(cut-a)*(1-right)-m*(integral(cut)-integral(a)))
    lower=lo+hi+width*right+gain
    if m==2:
        r=min(k,n+1-k)
        assert lower==F(k,n+1)-F(r*comb(2*r,r),(n+1)*4**r)
    return lower,lo+hi+width*left,right,left
def cdf(n,m,k,x):
    if x<=F(1,m):
        a=poly(n,m,k-1);y=x
    else:
        assert x>=1-F(1,m)
        y=1-x;a=[1]+[0]*n
        for _ in range(m):
            a=[sum(comb(j,i)*a[j-i] for i in range(n-k+1,j+1)) for j in range(n+1)]
    return 1-sum(comb(n,j)*c*y**j*(1-m*y)**(n-j) for j,c in enumerate(a))
def tests():
    for n in range(1,9):
        for k in range(1,n+1):
            assert iid(n,1,k)==F(k,n+1)
            for m in range(2,6):
                l,u,r,t=bounds(n,m,k)
                assert 0<=r<=t<=1 and 0<=l<=min(u,iid(n,m,k))<=1
                if m==2:assert l==u
                for x in (F(1,m+1),F(m,m+1)):
                    assert 0<=cdf(n,m,k,x)<=1
    # Enumerate sequences of single-hit rows, probability 1/(m+1) per symbol.
    cases=0
    for m in range(2,6):
        for n in range(1,6):
            rows=list(product(range(m+1),repeat=n))
            for k in range(1,n+1):
                for high in [False,True]:
                    x=F(m if high else 1,m+1)
                    def event(w):
                        return any((n-w.count(i) if high else w.count(i))>=k for i in range(m))
                    assert F(sum(map(event,rows)),len(rows))==cdf(n,m,k,x)
                    cases+=1
    print('direct row enumeration OK',cases)
    assert bounds(1,2,1)[0]==F(1,4)
    assert iid(1,2,1)==F(1,3)
if __name__=='__main__':
    tests()
    with (out/'coverage.csv').open('w',newline='') as f,(out/'fractions.csv').open('w',newline='') as g:
        w=csv.writer(f);v=csv.writer(g)
        for h in [w,v]:h.writerow('n k m fixed independent worst_lower worst_upper upper_minus_lower max_Pr_below_0.90'.split())
        for n in (9,19,49,99,199):
            k=9*(n+1)//10
            for m in (2,3,4,5,8,10):
                l,u,*_=bounds(n,m,k)
                ind=iid(n,m,k)
                vals=[F(k,n+1),ind,l,min(u,ind),min(u,ind)-l,cdf(n,m,k,F(9,10))]
                assert vals[4]>=0
                v.writerow([n,k,m,*vals]);r=[n,k,m,*map(float,vals)];w.writerow(r)
                if n==99:print(r)
