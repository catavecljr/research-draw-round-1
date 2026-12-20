"""Second finite checker: unordered partitions, no min-product DP, no mask loop."""
from collections import defaultdict
from itertools import permutations
from math import comb,prod,log2
from pathlib import Path
import csv
OUT=Path(__file__).resolve().parents[1]/'results'
def parts(n,j,m=1):
    if j==1:
        if n>=m: yield (n,)
    else:
        for v in range(m,n//j+1):
            for p in parts(n-v,j-1,v):yield (v,)+p
def evaluate(p):
    # Append current bit to retained subsequence, or skip it.
    dp=[{0:1},{},{},{}]
    bit=0
    n=sum(p)
    for length in p:
        for _ in range(length):
            nxt=[defaultdict(int) for _ in range(4)]
            for j in range(4):
                for x,r in dp[j].items():
                    nxt[j][2*x+bit]+=r
                    if j<3:nxt[j+1][x]+=r
            dp=nxt
            bit^=1
        bit^=1
    assert sum(dp[3].values())==comb(n,3)
    return prod(pow(r,r) for r in dp[3].values())
def bound(n,k):
    a=k-1
    b=max(0,k-2)
    return pow(a,a*(n-k))*pow(b,b*b)
counts=defaultdict(int)
partitions=0
for n in range(7,130):
    N=n-2
    target=N**(N*N)
    for d in range(1,n):
        r=2**(d*N*(N-1))
        if r>target: break
        if d==1 and n>=34: continue
        t=N-2*d
        if t>0 and r*t**(N*t)>target*(d+1)**(N*t):continue
        for p in parts(n,d+1):
            partitions+=1
            if r*prod(bound(n,k) for k in p)>target: continue
            for order in sorted(set(permutations(p))):
                assert evaluate(order)>target
                counts[n,d]+=1
with (OUT/'bridge.csv').open() as f:
    assert dict(counts)=={(int(row['n']),int(row['d'])):int(row['checked_directly']) for row in csv.DictReader(f) if row['method']=='direct'}
print('Unordered partitions tested',partitions,'direct prefix DPs',sum(counts.values()))
pts=[]
with (OUT/'small.csv').open() as f:
    for row in csv.DictReader(f):
        n=int(row['n'])
        if n>=7:
            delta=(log2(int(row['second_Q']))-log2(int(row['min_Q'])))/comb(n,3)
            pts.append((n,delta))
print('Entropy gaps to next rank (bits)',pts)
svg=['<svg xmlns="http://www.w3.org/2000/svg" width="800" height="390" viewBox="0 0 800 390"><rect width="800" height="390" fill="#faf9f6"/><g fill="#173742" font-family="sans-serif"><text x="34" y="39" font-weight="bold" font-size="22">Entropy gap to second place (bits)</text>']
for i,(n,v) in enumerate(pts):
    x=55+89*i
    h=v/max(t for _,t in pts)*213
    svg.append(f'<rect x="{x}" y="{310-h:.2f}" width="57" height="{h:.2f}" fill="#007567"/><text x="{x}" y="{300-h:.2f}" font-size="15">{v:.5f}</text><text x="{x+19}" y="335">{n}</text>')
svg.append('<text x="310" y="370">Received length n</text></g></svg>')
(OUT/'gaps.svg').write_text('\n'.join(svg))
print('PASS')
