"""Exact head-to-head pattern races. No floating point root decisions."""
import csv,itertools,math
from pathlib import Path
from collections import Counter,defaultdict
from functools import lru_cache
import sympy as S
x=S.Symbol('x')
OUT=Path(__file__).resolve().parents[1]/'results'
OUT.mkdir(exist_ok=True)
@lru_cache(None)
def autom(w):
    return [[max(k for k in range(len(w)+1) if (w[:i]+c).endswith(w[:k])) for c in 'TH'] for i in range(len(w))]
def transitions(a,b):
    m,n=len(a),len(b)
    rows=[]
    for A in autom(a):
        for B in autom(b):
            rows.append([(i+j,r*n+s if r<m and s<n else -1,int(r==m)-int(s==n)) for i,r in enumerate(A) for j,s in enumerate(B)])
    return rows
def det(M):
    # fraction-free Bareiss, with row interchanges
    n=len(M)
    sign=old=1
    for k in range(n-1):
        if M[k][k]==0:
            r=next((r for r in range(k+1,n) if M[r][k]),None)
            if r is None: return 0
            M[k],M[r]=M[r],M[k]
            sign=-sign
        row=M[k]
        pivot=row[k]
        for i in range(k+1,n):
            v=M[i]
            a=v[k]
            for j in range(k+1,n):
                v[j]=(v[j]*pivot-a*row[j])//old
        old=pivot
    return sign*M[-1][-1]
def sample(rows,t):
    n=len(rows)
    M=[[0]*n for _ in rows]
    rhs=[]
    w=[1,t,t*t]
    for i,row in enumerate(rows):
        M[i][i]=(1+t)**2
        r=0
        for k,j,v in row:
            if j<0: r+=w[k]*v
            else: M[i][j]-=w[k]
        rhs.append(r)
    D=det([r[:] for r in M])
    for i,r in enumerate(rhs): M[i][0]=r
    return det(M),D
def interpolate(y):
    # Newton basis binom(x-1,j)
    coeff=[0]*len(y)
    basis=[1]
    for j in range(len(y)):
        c,r=divmod(y[0],math.factorial(j))
        assert not r
        for i,b in enumerate(basis): coeff[i]+=b*c
        basis=[a-(j+1)*b for a,b in zip([0]+basis,basis+[0])]
        y=[b-a for a,b in zip(y,y[1:])]
    return S.Poly.from_list(coeff[::-1],x,domain='ZZ')
def solve(a,b):
    rows=transitions(a,b)
    P,Q=map(interpolate,zip(*(sample(rows,t) for t in range(1,2*len(rows)+2))))
    z=2*len(rows)+4
    assert (P.eval(z),Q.eval(z))==sample(rows,z)
    g=P.gcd(Q)
    return P.exquo(g),Q.exquo(g)
def roots(p):
    if p.is_zero: return None
    return sum(int(h.count_roots(0,S.oo)) - int(h.eval(0)==0) for h,k in p.sqf_list()[1] if k%2)
def signature(a):
    return tuple((k,a[:k].count('H')) for k in range(1,len(a)+1) if a[:k]==a[-k:])
def flip(a): return a.translate(str.maketrans('HT','TH'))
def key(a,b):
    return min(tuple(sorted(map(signature,(u,v)))) for u,v in [(a,b),(flip(a),flip(b))])
def census(limit=4):
    words=[''.join(w) for n in range(1,limit+1) for w in itertools.product('HT',repeat=n)]
    groups=defaultdict(list)
    for a,b in itertools.combinations(words,2): groups[key(a,b)].append((a,b))
    tally=defaultdict(Counter)
    with (OUT/'classes.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['A','B','size','flips','extrema','P_ascending','Q_ascending'])
        for items in groups.values():
            a,b=items[0]
            P,Q=solve(a,b)
            r=roots(P)
            e=roots(P.diff()*Q-P*Q.diff())
            w.writerow([a,b,len(items),r,e,*[' '.join(map(str,p.all_coeffs()[::-1])) for p in [P,Q]]])
            tally[len(a),len(b)][r,e]+=len(items)
    assert sum(map(lambda c:sum(c.values()),tally.values()))==math.comb(len(words),2)
    for k,v in tally.items(): print(k,dict(v))
    print('classes',len(groups))
if __name__=='__main__':
    census()
    for a,b in [('HTTH','THHT'),('HHT','HTH')]:
        P,Q=solve(a,b)
        print(a,b,'2W-1:',S.factor(P.as_expr()),'/',S.factor(Q.as_expr()))
        print('slope numerator:',S.factor((P.diff()*Q-P*Q.diff()).as_expr()))
    print('PASS')
