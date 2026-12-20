"""Build an ordinary graph and compute the full independence polynomial via vertex DP."""
import tree,csv,json
from math import comb
def times(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):r[i+j]+=x*y
    return r
def plus(a,b):
    r=a.copy()+[0]*max(0,len(b)-len(a))
    for i,x in enumerate(b):r[i]+=x
    return r
def direct(A):
    edges=[(i,i+1) for i in range(8)]+[(4,9)]
    n=10
    for v,m in zip([0,3,9,5,8],A):
        for _ in range(m):
            edges.extend([(v,n),(n,n+1)]);n+=2
    G=[[] for _ in range(n)]
    for u,v in edges:G[u].append(v);G[v].append(u)
    def rec(u,p):
        free=[1];take=[0,1]
        for v in G[u]:
            if v!=p:
                a,b=rec(v,u)
                free=times(free,plus(a,b));take=times(take,a)
        return free,take
    P=plus(*rec(0,None))
    assert len(P)==n//2+1 and P[:3]==[1,n,comb(n,2)-n+1]
    return P,edges
def test(A):
    P,E=direct(A)
    assert tuple(P[:-4:-1])==tree.top(*A)
    return P,E
if __name__=='__main__':
    A=(9,3,4,3,9)
    P,E=test(A)
    assert P[-1]==272465
    (tree.out/'witness.json').write_text(json.dumps(dict(edges=E,coeffs=P),indent=1))
    print('witness',P[-3:],tree.gap(P[:-4:-1]))
    n=0
    for s in range(9):
        for A in tree.allocations(s):test(A);n+=1
    with (tree.out/'failures.csv').open() as f:
        rows=list(csv.reader(f))[1:]
    for row in rows:
        A=tuple(map(int,row[:5]));P,_=test(A)
        assert list(map(int,row[6:9]))==P[:-4:-1] and tree.gap(P[:-4:-1])==int(row[-1])<0
    print('small allocations',n,'all negative rows',len(rows),'OK')
    with (tree.out/'neighbors.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['from','to','gap'])
        for i in range(5):
            for j in range(5):
                if i==j:continue
                B=[9,3,4,3,9];B[i]-=1;B[j]+=1
                P,_=test(B);w.writerow([i+1,j+1,tree.gap(P[:-4:-1])])
