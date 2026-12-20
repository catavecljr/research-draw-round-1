"""Exact finite bridge for binary three-insertion input entropy. Python 3.10+."""
from math import comb, prod
from itertools import combinations
from pathlib import Path
from collections import Counter
import csv

OUT=Path(__file__).resolve().parents[1]/'results'
OUT.mkdir(exist_ok=True)
def q(t):
    return t**t if t>1 else 1
def block(n,k):
    return q(k-1)**(n-k)*q(k-2)**max(0,k-2)
def direct(s):
    c=Counter(s[:i]+s[i+1:j]+s[j+1:k]+s[k+1:] for i,j,k in combinations(range(len(s)),3))
    assert sum(c.values())==comb(len(s),3)
    return prod(q(t) for t in c.values()),Counter(c.values())
def one(a,b):
    u,v=a-1,b-1
    N=u+v
    h=Counter()
    for t,r in [(u,u-2),(v,v-2),(u+1,v-1),(v+1,u-1),(N,1),(2*N-2,1),(2,comb(u-2,2)+comb(v-2,2)+(u-1)*(v-1))]:
        h[t]+=r
    return +h
def word(parts):
    s='0'
    for i,k in enumerate(parts):
        if i: s+=s[-1]
        for _ in range(k-1): s+='1' if s[-1]=='0' else '0'
    return s

def bridge(n,out):
    N=n-2
    target=N**(N*N)
    assert direct(word([n]))[0]==target
    blocks=[0]+[block(n,k) for k in range(1,n+1)]
    # D[j][s] minimizes product for j positive parts summing to s
    D=[[1]+[0]*n,blocks]
    for d in range(1,n):
        run=1<<(d*N*(N-1))
        if run>target:
            out.writerow([n,d,'run_tail',0,0])
            break
        j=d+1
        if d==1 and N>=32:
            out.writerow([n,d,'one_analytic',0,0])
            continue
        t=N-2*d
        if t>0 and (1<<(d*(N-1)))*t**t>N**N*j**t:
            out.writerow([n,d,'jensen',0,0])
            continue
        while len(D)<=j:
            h=len(D)
            D.append([0]*h+[min(blocks[k]*D[h-1][s-k] for k in range(1,s-h+2)) for s in range(h,n+1)])
        if run*D[j][n]>target:
            out.writerow([n,d,'dp',0,0])
            continue
        def walk(s,j,prefix,weight):
            if j==1:
                if weight*blocks[s]<=target: yield prefix+[s]
                return
            for k in range(1,s-j+2):
                w=weight*blocks[k]
                if w*D[j-1][s-k]<=target:
                    yield from walk(s-k,j-1,prefix+[k],w)
        tested=0
        for parts in walk(n,j,[],run):
            val,h=direct(word(parts))
            assert val>target,(parts,val,target)
            tested+=1
        assert tested
        out.writerow([n,d,'direct',tested,comb(n-1,d)])
with (OUT/'bridge.csv').open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['n','d','method','checked_directly','compositions_if_direct'])
    for n in range(7,130): bridge(n,w)
print('Exact bridge passed: 7 <= n <= 129, d>=1 (analytic d=1 from n=34).')
with (OUT/'small.csv').open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['n','words','min_Q','winners','second_Q','second_example'])
    for n in range(3,15):
        scores={}
        for x in range(1<<n):
            s=format(x,'0%db'%n)
            val,h=direct(s)
            scores.setdefault(val,[]).append(s)
        vs=sorted(scores)
        if n>=7: assert scores[vs[0]]==[word([n]),word([n]).translate(str.maketrans('01','10'))]
        w.writerow([n,2**n,vs[0],' '.join(scores[vs[0]]),vs[1] if len(vs)>1 else '',scores[vs[1]][0] if len(vs)>1 else ''])
        print(n,len(scores[vs[0]]),scores[vs[0]][0])
count=0
for n in range(7,42):
    for a in range(3,n-2):
        _,h=direct(word([a,n-a]))
        assert h-Counter({1:h[1]})==one(a,n-a),(a,n-a,h,one(a,n-a))
        count+=1
print('One-defect non-singleton histogram cross-checks:',count)
print('PASS')
