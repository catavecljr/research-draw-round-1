"""Finite spectrum survey, inclusive speed cap. Python 3.10+."""
from itertools import combinations
from math import gcd, comb
from fractions import Fraction as F
from pathlib import Path
import csv, sys
out=Path(__file__).resolve().parents[1]/'results'
out.mkdir(exist_ok=True)
def dist(v,a,d):
    r=v*a%d
    return min(r,d-r)
def maximum(s):
    best=F(0); when=None
    for d in sorted({x+y for x,y in combinations(s,2)}):
        for a in range(1,d//2+1):
            r=min(dist(v,a,d) for v in s)
            if r*best.denominator>d*best.numerator:
                best=F(r,d);when=F(a,d)
    return best,when

def survey(n,B):
    # Each time gives a clause: some selected speed must block it.
    clauses=set()
    for d in range(2,2*B):
        for a in range(1,d//2+1):
            if gcd(a,d)==1:
                clauses.add(sum(1<<(v-1) for v in range(1,B+1) if n*dist(v,a,d)<d))
    masks=[]
    for c in sorted(clauses,key=lambda x:(x.bit_count(),x)):
        if not any(m&c==m for m in masks): masks.append(c)
    hits={1<<j:sum(1<<i for i,m in enumerate(masks) if m>>j&1) for j in range(B)}
    rows=[];nodes=0
    def dfs(missing,free,chosen):
        nonlocal nodes
        nodes+=1
        left=n-len(chosen)
        if free.bit_count()<left:return
        if not missing:
            for tail in combinations([i+1 for i in range(B) if free>>i&1],left):
                s=tuple(sorted(chosen+tail))
                val,t=maximum(s)
                k=val.denominator-n*val.numerator
                assert k>0
                rows.append((' '.join(map(str,s)),str(val),str(t),k,gcd(*s)))
            return
        if not left:return
        options=masks[(missing&-missing).bit_length()-1]&free
        while options:
            bit=options&-options;options-=bit;free-=bit
            rem=missing & ~hits[bit]
            if left==1 and rem:continue
            dfs(rem,free,chosen+(bit.bit_length(),))
    dfs((1<<len(masks))-1,(1<<B)-1,())
    assert len(set(x[0] for x in rows))==len(rows)
    return sorted(rows),[n,B,comb(B,n),len(clauses),len(masks),nodes,len(rows),sum(x[-1]==1 for x in rows),' '.join(map(str,sorted(set(x[3] for x in rows))))]
def write(p,head,rows):
    with (out/p).open('w',newline='',encoding='utf8') as f:
        w=csv.writer(f);w.writerow(head.split());w.writerows(rows)
if __name__=='__main__':
    summary=[]
    for p in sys.argv[1:]:
        n,B=map(int,p.split(','))
        rows,stats=survey(n,B);print(stats,flush=True);summary.append(stats)
        write(f'n{n}_B{B}.csv','speeds ML time k gcd',rows)
    write('summary.csv','n B subsets distinct_clauses minimal_clauses nodes below primitive k_values',summary)
