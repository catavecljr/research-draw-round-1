"""Alternative checker: intervals and a direct small exhaustive survey."""
from search import F,combinations,gcd,survey,maximum,dist,out,write
from pathlib import Path
import csv

def feasible(s,d,strict):
    # Intersect intervals on which ||v t|| >= d (or > d).
    parts=[(F(0),F(1))]
    for v in s:
        nextparts=[]
        for a,b in parts:
            for j in range(int(a*v),min(v,int(b*v)+1)):
                l=max(a,(j+d)/v);r=min(b,(j+1-d)/v)
                if l<r or (not strict and l==r):nextparts.append((l,r))
        parts=nextparts
        if not parts:return False
    return True
def check(s,d,t):
    assert min(dist(v,t.numerator,t.denominator) for v in s)*d.denominator==d.numerator*t.denominator
    assert not feasible(s,d,True),(s,d,t)
def family(N,q):
    p=next(i for i in range(2,N) if gcd(i,N)==1)
    s=(*range(1,N),N+1,q*N)
    d=max(F(1,N+2),F(q,q*N+p))
    t=F(1,N+2) if p>=2*q else F((-pow(p,-1,N))%N,N)+d/(q*N)
    check(s,d,t)
    return N,q,p,str(d),str(t),d.denominator-(N+1)*d.numerator
if __name__=='__main__':
    cnt=0
    for n in range(3,9):
        B=13
        r,_=survey(n,B)
        actual={tuple(map(int,row[0].split())) for row in r}
        expect=set()
        for s in combinations(range(1,B+1),n):
            if not feasible(s,F(1,n),False):expect.add(s)
            cnt+=1
        assert actual==expect
    print('all small subsets',cnt,'OK')
    rows=[family(N,q) for N in range(3,101) for q in range(1,13)]
    rows+=[family(210,q) for q in range(6,12)]
    write('family.csv','N q p ML time k',rows)
    print('family cases',len(rows),'OK')
    cnt=0
    for f in sorted(out.glob('n*_B*.csv')):
        with f.open() as h:
            for r in csv.DictReader(h):
                s=tuple(map(int,r['speeds'].split()));d=F(r['ML'])
                check(s,d,F(r['time']))
                assert int(r['k'])==d.denominator-len(s)*d.numerator>0
                cnt+=1
    print('saved below-threshold witnesses incl. pilots',cnt,'OK')
