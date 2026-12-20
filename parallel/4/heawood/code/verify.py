"""Independent checks via cuts and a Kronecker transform at q=1."""
from pathlib import Path
from math import comb
import numpy as np, json, csv, sys
from fractions import Fraction as F
out=Path(__file__).resolve().parents[1]/'results'
info=json.loads((out/'summary.json').read_text())
diff=json.loads((out/'differences.json').read_text())
edges=[(u,v) for u in range(7) for v in range(7,14) if (v-7-u)%7 in (0,1,3)]
edges.sort(key=lambda e:(e[0],(e[1]-7-e[0])%7))
assert [list(e) for e in edges]==info['edges']
N=2**21
bad=np.zeros(N,bool)
for X in range(1,2**13):
    cut=sum(1<<i for i,(a,b) in enumerate(edges) if ((X>>a)^(X>>b))&1)
    bad[cut]=True
for i in range(21):
    block=bad.reshape(-1,2,2**i)
    block[:,1,:]|=block[:,0,:]
pop=np.fromiter((i.bit_count() for i in range(N)),dtype=np.uint8,count=N)
assert np.all(bad[pop>8])
groups=[np.flatnonzero(pop==r) for r in range(22)]
ties=np.load(out/'ties.npz')
regular=[r for r in range(22) if r not in (9,12)]
pairs={9:(301283,317642),12:(354139,318299)}
live=[g.copy() for g in groups]
near={r:g.copy() for r,g in enumerate(groups) if r in pairs}
# Use raw counts of intersection sizes to check the polynomial gaps at all q.
def hist(D,i):
    return np.bincount(pop[D&i],minlength=9).tolist()
for j in range(9):
    good=(~bad)&(pop==j)
    D=np.flatnonzero(good)
    assert len(D)==int(next(x['winner'] for x in csv.DictReader((out/'coefficients.csv').read_text().splitlines()) if int(x['j'])==j and x['t']=='0'))
    v=good.astype(np.int32)
    for i in range(21):
        a=v.reshape(-1,2,2**i)
        a[:,0,:]+=a[:,1,:]
        a[:,1,:]+=a[:,0,:]
    for r,g in enumerate(groups):
        win=int(v[g].max())
        h=live[r]
        live[r]=h[v[h]==win]
        if r in regular: assert v[info['winners'][r]]==win
        if r in pairs:
            h=near[r]
            near[r]=h[v[h]==v[h].max()]
            a,b=pairs[r]
            A,B=hist(D,a),hist(D,b)
            if j>=3:
                assert [sum(comb(k,t)*(A[k]-B[k]) for k in range(t,j+1)) for t in range(j+1)]==diff[f'{r},{j}']
    print('cuts verified j',j,'valid',len(D))
for r in regular:
    assert np.array_equal(live[r],ties[str(r)])
for r,(a,b) in pairs.items():
    assert not len(live[r])
    assert np.array_equal(near[r],ties[str(r)]) and a in near[r]
    assert v[b]==v[groups[r]].max()
    print('r',r,'near ties',len(near[r]),'tree ties',int((v[groups[r]]==v[b]).sum()))
# Bracket the unique positive crossing using exact integer arithmetic.
def crossing(r,q):
    c=[sum(a*q**(j-t) for t,a in enumerate(diff[f'{r},{j}'])) for j in range(5,9)]
    def sign(p):
        return sum(c[i]*p**i*(1-p)**(3-i) for i in range(4))
    lo,hi=F(0),F(1)
    assert sign(lo)>0>sign(hi)
    for _ in range(64):
        mid=(lo+hi)/2
        if sign(mid)>0:lo=mid
        else:hi=mid
    return lo,hi
xs=[1,2,3,4,5,8,10,16,32,64,128,256,512,1024]
with (out/'thresholds.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['r','q','lo','hi','p','q_times_p'])
    for r in pairs:
        for q in xs:
            lo,hi=crossing(r,q)
            w.writerow([r,q,str(lo),str(hi),float(hi),float(q*hi)])
            if q in (1,10,1024):print(r,q,float(hi),float(q*hi))
print('PASS',sys.version.split()[0],np.__version__)
