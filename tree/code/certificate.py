"""Standard-library certificate checker. Independent enumeration of core subsets."""
from fractions import Fraction as Q
from math import comb,lcm
from itertools import product
from pathlib import Path
import csv,json

out=Path(__file__).resolve().parents[1]/'results'
zero=(0,)*6
class Poly(dict):
    def __add__(self,p):
        t=Poly(self)
        for k,v in p.items(): t[k]=t.get(k,0)+v
        return Poly((k,v) for k,v in t.items() if v)
    def __mul__(self,p):
        if not isinstance(p,dict):return Poly((k,v*p) for k,v in self.items() if v*p)
        t=Poly()
        for e,v in self.items():
            for f,w in p.items():
                k=tuple(i+j for i,j in zip(e,f))
                t[k]=t.get(k,0)+v*w
        return Poly((k,v) for k,v in t.items() if v)

one=Poly({zero:1})
a,z,b,c,B,C=[Poly({tuple(int(i==j) for i in range(6)):1}) for j in range(6)]
# An occupied core site allows one choice on a nonempty attached matching
# edge, an unoccupied site two. Factor out 2^a on each outer site.
def attach(p,t,k):
    return [p,p*t*Q(1,k),p*t*(t+one*(-1))*Q(1,2*k*k)]
sites=[(0,a,z,one),(3,b,one,B),(9,c,one,C),(5,b,one,B),(8,a,z,one)]
core=[(i,i+1) for i in range(8)]+[(4,9)]
T=[Poly() for _ in range(3)]
counts=[0]*3
for bits in product([0,1],repeat=10):
    if any(bits[i]*bits[j] for i,j in core):continue
    r=5-sum(bits)
    if r>2:continue
    counts[r]+=1
    v=[one]+[Poly() for _ in range(2-r)]
    for i,t,h,l in sites:
        u=attach(h,t,1) if bits[i] else attach(l,t,2)
        v=[sum((v[j]*u[k-j] for j in range(k+1)),Poly()) for k in range(len(v))]
    for j,p in enumerate(v):T[r+j]=T[r+j]+p
F=(T[1]*T[1]+T[0]*T[2]*(-1))*4
def read(file):
    with (out/file).open() as f:return list(csv.reader(f))[1:]
gaprows=read('gap_poly.csv')
assert len(F)==len(gaprows) and F=={tuple(map(int,r[:-1])):Q(r[-1]) for r in gaprows}
assert [(key,x) for key,x in F.items() if x<0]==[((0,0,0,0,2,1),-16)]
assert [max(k[4]+k[5] for k in F if k[1]==j) for j in range(5)]==[3,4,6,6,6]
assert F[0,2,0,0,4,2]==48
assert [k for k in F if k[1]==2 and k[4]+k[5]==6]==[(0,2,0,0,4,2)]
assert max(k[0]+k[2]+k[3] for k in F)==2
assert sum(v for k,v in F.items() if k[1])==15246
diag=Poly()
for (i,j,l,m,p,q),v in F.items():
    if not j:diag=diag+Poly({(i,l+m,p+q):v})
assert diag=={(2,0,0):2,(1,0,1):20,(1,1,0):12,(1,0,0):9,
              (0,0,3):-16,(0,0,2):68,(0,1,1):70,(0,0,1):48,
              (0,2,0):18,(0,1,0):30,(0,0,0):12}
assert [k for k in F if k[1]==0 and k[4]+k[5]==3]==[(0,0,0,0,2,1)]
assert [(k,x) for k,x in F.items() if k[1]==0 and k[0]>=2]==[((2,0,0,0,0,0),2)]
assert all(k[4]+k[5]<=1 for k in F if k[0]==1 and k[1]==0)
print('independent core subset enumeration by deficit',counts,'gap terms',len(F))
def shift(n,tail):
    ans=Poly()
    for (i,j,*rest),v in F.items():
        for k in range(i+1 if tail else 1):
            key=(k,j if tail else 0,*rest)
            term=Q(v*comb(i,k)*n**(i-k),2**((n-3 if tail else n)*j))
            ans[key]=ans.get(key,0)+term
    return ans
cert=read('convex.csv')
for name,r in [('D0',0),('diff1',1),('diff2',2),('diff_tail',3)]:
    p=shift(r,r==3)
    if r:p=p+shift(r+1,r==3)*(-2)+shift(r+2,r==3)
    rows=[s for s in cert if s[0]==name]
    assert len(rows)==len(p) and p=={tuple(map(int,s[1:-1])):Q(s[-1]) for s in rows}
    assert p[zero]>0 and min(p.values())>0
    print(name,len(p),'coefficients OK')
cases=json.loads((out/'grid.json').read_text())
assert {(r['b'],r['c']) for r in cases}==set(product(range(13),repeat=2))
scale=lcm(*(Q(v).denominator for v in F.values()))
for r in cases:
    i,j=r['b'],r['c']
    terms={}
    for (k,h,l,m,p,q),v in F.items():
        terms[k,h]=terms.get((k,h),0)+int(scale*v)*i**l*j**m*2**(p*i+q*j)
    def value(n):
        return sum((v*n**k)<<((4-h)*n) for (k,h),v in terms.items())
    if i==j:
        if i<4:assert not r['negative']
        else:
            (left,right),=r['negative']
            assert left==([9,10,11,12,14][i-4] if i<9 else (3*i+1)//2+1)
            P0=lambda n:sum(v*n**k for (k,h),v in terms.items() if h==0)
            assert P0(right)<0<=P0(right+1)
            if i in [9,10]:print('diagonal base case t =',i,'L =',left,'D(L) < 0 checked below')
    assert not r['zero']
    if r['negative']:
        (lo,hi),=r['negative']
        assert lo>0 and hi>=lo
        assert value(lo-1)>0>value(lo) and value(hi+1)>0>value(hi)
    else:
        # If two consecutive values are positive and nondecreasing,
        # convexity guarantees positivity forever.
        prev=value(1)
        assert prev>0
        for n in range(2,r['positive_from']+5):
            cur=value(n)
            assert cur>0
            if cur>=16*prev:break
            prev=cur
        else:raise AssertionError(r)
print('all',len(cases),'intervals or empty cases independently certified')
