"""Minimum dimension within the theorem's family, up to CAP. Baseline k=1 is included."""
from search import gcd,write,F
CAP=2500
best={1:(4,3,1,1,2,'1/5')}
tested=0
for N in range(3,CAP):
    p=2
    for h in range(1,min(N-2,CAP-N)+1):
        if p<=h:p=h+1
        while gcd(p,N)>1:p+=1
        # strictly between 1/(n+1) and 1/n
        for q in range(p//(h+1)+1,(p-1)//h+1):
            tested+=1
            k=(p-h*q)//gcd(q,p)
            record=(N+h,N,h,q,p,str(F(q,q*N+p)))
            if k not in best or record<best[k]:best[k]=record
rows=[(k,*best[k]) for k in sorted(best)]
write('minima.csv','k n N h q p ML',rows)
print('cap',CAP,'nonbaseline interior tuples',tested)
for row in rows:print(row)
