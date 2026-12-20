"""All balanced long-edge markings of the Heawood graph. Python 3.12, NumPy."""
from pathlib import Path
from itertools import combinations
from math import comb
import numpy as np, csv, json
OUT=Path(__file__).resolve().parents[1]/'results'
OUT.mkdir(exist_ok=True)
E=[(a,7+(a+d)%7) for a in range(7) for d in (0,1,3)]
m=len(E)
N=1<<m
pop=np.zeros(N,dtype=np.uint8)
for b in range(m):
    pop[1<<b:2<<b]=pop[:1<<b]+1
groups=[np.flatnonzero(pop==r) for r in range(m+1)]
def connected(D):
    par=list(range(14))
    def root(i):
        while i!=par[i]: i=par[i]
        return i
    left=13
    for k,(a,b) in enumerate(E):
        if k in D: continue
        x,y=root(a),root(b)
        if x!=y:
            par[x]=y
            left-=1
            if not left: return True
    return False
def zeta(x,up):
    for b in range(m):
        a=x.reshape(-1,2,1<<b)
        if up: a[:,1,:]+=a[:,0,:]
        else: a[:,0,:]+=a[:,1,:]
def coeff(j):
    x=np.zeros(N,dtype=np.int32)
    for D in combinations(range(m),j):
        if connected(D): x[sum(1<<k for k in D)]=1
    zeta(x,False)
    A=[]
    for t in range(j+1):
        y=np.where(pop==t,x,np.int32(0))
        zeta(y,True)
        assert y.max()==comb(j,t)*x[0]
        A.append(y)
    print('j',j,'connected deletions',x[0],flush=True)
    return A
def main():
    # First pass picks the lexicographic winner (j increasing, q powers descending).
    # Store only maxima and winner counts. Second pass checks every competitor.
    candidates=[g.copy() for g in groups]
    rows=[]
    for j in range(9):
        A=coeff(j)
        for t,y in enumerate(A):
            for r,g in enumerate(groups):
                h=candidates[r]
                candidates[r]=h[y[h]==y[h].max()]
                rows.append([r,j,t,int(y[candidates[r][0]]),int(y[g].max()),len(candidates[r])])
        del A,y
    winners=[int(g[0]) for g in candidates]
    np.savez_compressed(OUT/'ties.npz',**{str(r):g for r,g in enumerate(candidates)})
    print('ties', list(map(len,candidates)),flush=True)
    with (OUT/'coefficients.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['r','j','t','winner','max','remaining']);w.writerows(rows)
    # Evaluate coefficients in powers of q-1, including q=1 directly.
    violations=[]
    tests=[]
    for j in range(3,9):
        A=coeff(j)
        for r,g in enumerate(groups):
            i=winners[r]
            B=np.stack([y[i]-y[g] for y in A]).astype(np.int64)
            for s in range(j+1):
                diff=sum(comb(j-t,s)*B[t] for t in range(j-s+1))
                tests.append([r,j,s,int(diff.min()),int(np.sum(diff<0)),int(np.sum(diff==0))])
                if diff.min()<0:
                    k=int(g[diff.argmin()])
                    violations.append([r,j,s,i,k,[int(y[i]-y[k]) for y in A]])
        del A
    with (OUT/'shift.csv').open('w',newline='') as f:
        w=csv.writer(f); w.writerow(['r','j','power_q_minus_1','min_gap','negative','equal']); w.writerows(tests)
    (OUT/'summary.json').write_text(json.dumps(dict(edges=E,winners=winners,ties=list(map(len,candidates)),violations=violations),indent=1))
    print('negative cells',len(violations),'examples',violations[:6])
if __name__=='__main__':main()
