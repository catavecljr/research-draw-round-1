"""General h. Independent exact optimization for small sets. No prime search required."""
from check import check
from search import gcd,F,maximum,write
def sample(N,h,q):
    p=next(i for i in range(h+1,N) if gcd(i,N)==1)
    V=(*range(1,N),*range(N+1,N+h+1),q*N)
    d=max(F(1,N+h+1),F(q,q*N+p))
    t=F(1,N+h+1) if p>=q*(h+1) else F((-pow(p,-1,N))%N,N)+d/(q*N)
    check(V,d,t)
    if N<=9:assert maximum(V)[0]==d
    return N,h,q,p,str(d),str(t),str(1/d-N-h)
if __name__=='__main__':
    rows=[sample(N,h,q) for N in range(3,25) for h in range(1,N-1) for q in range(1,9)]
    write('extension.csv','N h q p ML time offset',rows)
    print('arbitrary h interval OK',len(rows),'also pair sums',sum(r[0]<=9 for r in rows))
    for args in [(6,1,3),(12,1,3),(30,1,4),(30,2,3),(210,1,6)]:
        print(sample(*args))
