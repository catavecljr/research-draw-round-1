"""Classify all a >= 0 for (a,b,c,b,a). Integer interpolation and tail bounds."""
import csv, json
from tree import add,mul,shift,power,centre,top,gap,out
from fractions import Fraction as F
from math import comb

def evaluate(a,z,b,c):
    # evaluate 4*gap after dividing each arm by 2^a, treating z independently
    u=(1,F(a,2),F(a*(a-1),8))
    v=(z,a*z,comb(a,2)*z)
    W=add(mul((1,1,0),u),v)
    H0=mul(power(2,b),add(mul((1,1,0),v),shift(mul((2,1,0),u))))
    H=add(H0,mul(power(1,b),W))
    return 4*gap(add(mul(centre(c),mul(H,H)),mul(power(2,c),mul(H0,H0))))

def interpolate(vals):
    # Newton interpolation on 0,...,d. Return ascending monomial coefficients.
    n=len(vals)
    ans=[F(0)]*n
    basis=[F(1)]
    for i in range(n):
        for j,t in enumerate(basis):ans[j]+=t*vals[0]
        vals=[y-x for x,y in zip(vals,vals[1:])]
        basis=[(x-i*y)/(i+1) for x,y in zip([F(0)]+basis,basis+[F(0)])]
    return ans

def coefficients(b,c):
    rows=[interpolate([evaluate(a,z,b,c) for z in range(5)]) for a in range(3)]
    raw=[interpolate(list(v)) for v in zip(*rows)]
    assert all(x.denominator==1 for row in raw for x in row)
    return [[int(x) for x in row] for row in raw]

def val(poly,x):
    const,lin,quad=poly
    return const+x*(lin+x*quad)

def scaled(P,a):
    return sum(val(r,a)<<((4-j)*a) for j,r in enumerate(P))

def classify(b,c):
    P=coefficients(b,c)
    # |sum j>=1| <= 2^-a * R(a); R has nonnegative coefficients.
    R=[sum(abs(x) for x in col) for col in zip(*P[1:])]
    assert P[0][2]==2 and P[0][1]>0
    L=3
    while val(R,L)>=(1<<L):L+=1
    # For a>=L the error has abs <1, and P0 takes integral values.
    # Find the first positive P0, and handle a possible integral zero directly.
    hi=L
    while val(P[0],hi)<=0:hi*=2
    lo=L-1
    while hi-lo>1:
        mid=(lo+hi)//2
        if val(P[0],mid)>0:hi=mid
        else:lo=mid
    for a in {0,1,2,3,L-1,L,L+1,hi,hi-1}:
        assert scaled(P,a)==4*gap(top(a,b,c,b,a))
    neg=[];zero=[]
    for a in range(L):
        g=scaled(P,a)
        if g<0:neg.append([a,a])
        if g==0:zero.append(a)
    if hi>L:
        end=hi-1
        if val(P[0],end)==0:
            v=scaled(P,end)
            if v==0:zero.append(end)
            if v>=0:end-=1
        if end>=L:neg.append([L,end])
    intervals=[]
    for start,end in neg:
        if intervals and intervals[-1][-1]+1==start:intervals[-1][-1]=end
        else:intervals.append([start,end])
    return dict(b=b,c=c,P=P,L=L,positive_from=hi,negative=intervals,zero=zero)

if __name__=='__main__':
    cases=[classify(b,c) for b in range(13) for c in range(13)]
    (out/'grid.json').write_text(json.dumps(cases,indent=1))
    with (out/'grid.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow('b c L positive_from negative_intervals zero_points'.split())
        for x in cases:
            w.writerow([x['b'],x['c'],x['L'],x['positive_from'],json.dumps(x['negative']),json.dumps(x['zero'])])
    print('cases',len(cases),'with negative',sum(bool(x['negative']) for x in cases),
          'disconnected',sum(len(x['negative'])>1 for x in cases),'with zero',sum(bool(x['zero']) for x in cases))
    print('max L',max(x['L'] for x in cases),'max positive_from',max(x['positive_from'] for x in cases))
    print('b=3,c=4',cases[3*13+4])
    print('longest',max((e-s+1,b['b'],b['c'],s,e) for b in cases for s,e in b['negative']))
