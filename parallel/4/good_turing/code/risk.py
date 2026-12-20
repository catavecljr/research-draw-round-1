"""Enumerate exact multinomial outcomes and test the uniform expansion."""
from pathlib import Path
from fractions import Fraction as Q
from math import factorial,prod
import csv,sys,mpmath as mp
out=Path(__file__).resolve().parents[1]/'results'
out.mkdir(exist_ok=True)
def parts(n,m,lo=0,ordered=False):
    if m==1:
        if n>=lo:yield (n,)
        return
    for j in range(lo,n+1):
        for t in parts(n-j,m-1,j if ordered else 0,ordered):yield (j,)+t
def brute(w,n):
    d=sum(w)
    # Common denominator d^n * (n*d)^2, squared error in n times mass.
    num=total=0
    for z in parts(n,len(w)):
        prob=factorial(n)//prod(factorial(i) for i in z)*prod(a**b for a,b in zip(w,z))
        total+=prob
        num+=prob*(d*z.count(1)-n*sum(a for a,b in zip(w,z) if not b))**2
    assert total==d**n
    return Q(num,d**(n+2))
def diagonal(x,n):
    t=1-x/n
    return x*t**(n-1)+x*x*t**n
def pair(x,y,n):
    s=x+y
    return x*y*((s/n)**2-Q(1,n))*(1-s/n)**(n-2)
def formula(w,n):
    xs=[Q(n*i,sum(w)) for i in w]
    return sum(diagonal(x,n) for x in xs)+sum(pair(x,y,n) for i,x in enumerate(xs) for j,y in enumerate(xs) if i!=j)
def check():
    count=0
    with (out/'exact_grid.csv').open('w',newline='') as f:
        wr=csv.writer(f);wr.writerow(['m','n','weights_over_12','n2_risk'])
        for m in (2,3,4):
            for n in range(2,10):
                for w in parts(12,m,ordered=True):
                    val=brute(w,n)
                    assert val==formula(w,n),(m,n,w)
                    wr.writerow([m,n,' '.join(map(str,w)),str(val)])
                    count+=1
    print('exact grid PASS',count)
def objective(x,n,k):
    b=n-k*x
    def pair_mp(x,y):
        s=x+y
        return x*y*((s/n)**2-mp.mpf(1)/n)*(1-s/n)**(n-2)
    return k*diagonal(x,n)+diagonal(b,n)+k*(k-1)*pair_mp(x,x)+2*k*pair_mp(x,b)
def experiment():
    mp.mp.dps=65
    a=(1+mp.sqrt(5))/2
    f=lambda x:(x+x*x)*mp.exp(-x)
    h=lambda x:(x*x-x**3/2-x**4/2)*mp.exp(-x)
    u=lambda x:x*x*mp.exp(-2*x)
    print('a, f(a), h(a), u(a):',*[mp.nstr(fun(a),14) for fun in [lambda x:x,f,h,u]])
    with (out/'expansion.csv').open('w',newline='') as file:
        w=csv.writer(file);w.writerow(['m','n','x','n2_risk','first','second','second_resid_per_symbol','scaled_risk_resid','scaled_x_resid','abs_slope'])
        for m in (2,3,10,17,18,100,1000):
            k=m-1
            T=lambda x:h(x)-(k-1)*u(x)
            delta=-mp.diff(T,a)/mp.diff(f,a,2)
            for ratio in (100,1000,10000,100000,1000000):
                n=m*ratio
                fun=lambda x:objective(x,n,k)
                slope=lambda x:mp.diff(fun,x)
                x=mp.findroot(slope,(a-mp.mpf('.05'),a+mp.mpf('.05')))
                assert 1<x<mp.mpf('2.25') and abs(slope(x))<mp.mpf('1e-40') and mp.diff(fun,x,2)<0
                v=fun(x);v0=k*f(a);v1=v0+k*T(a)/n
                data=[x,v,v0,v1,(v-v1)/k,(v-v1)*n*n/k**3,(x-a-delta/n)*n*n/k**2,abs(slope(x))]
                w.writerow([m,n]+[mp.nstr(z,30) for z in data])
                if ratio==10000:print('n,m,x,n^2 risk,scaled residual',n,m,*[mp.nstr(z,15) for z in [x,v,data[5]]])
if __name__=='__main__':
    print('Python',sys.version.split()[0],'mpmath',mp.__version__)
    check();experiment()
