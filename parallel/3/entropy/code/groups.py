"""Direct test of the disjoint grouping in Section 4, independent of prove.py."""
from itertools import combinations
from collections import defaultdict
from math import comb
def test(a,b):
    n=a+b
    s=('01'*n)[:a]+('01'*n)[a-1:n-1]
    used=set()
    def put(G,m):
        assert len(G)==len(set(G))==m and used.isdisjoint(G)
        out=set()
        for i,j,k in G:
            assert 0<=i<j<k<n
            out.add(s[:i]+s[i+1:j]+s[j+1:k]+s[k+1:])
        assert len(out)==1
        used.update(G)
    middle=[]
    alternating=[]
    for p,q,rev in [(a,b,False),(b,a,True)]:
        def mask(L,R):
            g=tuple(i-1 for i in L)+tuple(p+j-1 for j in R)
            return tuple(n-1-i for i in reversed(g)) if rev else g
        same=defaultdict(list)
        # A triple with a neighboring pair has one singleton in the shortened block.
        for i,j,k in combinations(range(1,p+1),3):
            if k==j+1: same[i].append(mask([i,j,k],[]))
            elif j==i+1: same[k-2].append(mask([i,j,k],[]))
        for i in range(1,p-2):
            put(same[i]+[mask([i,p-1],[1])],p-1)
        alternating+=same[p-2]
        for j in range(1,q+1):
            adj=[mask([i,i+1],[j]) for i in range(1,p)]
            if j==1: alternating+=adj
            elif j==2: middle+=adj
            else: put(adj+[mask([p-1],[1,j])],p)
        for i,k in combinations(range(1,p-1),2):
            if k>=i+2: put([mask([i,k,p],[]),mask([i,k],[1])],2)
    put(middle,n-2)
    put(alternating,2*n-6)
    for i in range(1,a-1):
        for j in range(3,b+1):
            put([(i-1,a-1,a+j-1),(i-1,a,a+j-1)],2)
    u,v,N=a-1,b-1,n-2
    size=N*N-2*N-2+N+2*N-2+N*N-7*N+14
    assert len(used)==size<=comb(n,3)
    return size
cases=[test(a,n-a) for n in range(7,42) for a in range(3,n-2)]
print('Group disjointness and outputs:',len(cases),'splits,',sum(cases),'mask assignments')
print('PASS')
