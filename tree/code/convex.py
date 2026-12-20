"""Symbolic sign certificate for symmetric arms. Work in Q[a,z,b,c,B,C]."""
import sympy as s
from tree import mul,add,shift,out
a,z,b,c,B,C=s.symbols('a z b c B C')
def powers(t,T):return T,T*t/2,T*t*(t-1)/8
def ones(t):return 1,t,s.sympify(t)*(t-1)/2
u=powers(a,s.Integer(1))
v=tuple(x*z for x in ones(a))
W=add(mul(ones(1),u),v)
H0=mul(powers(b,B),add(mul(ones(a+1), (z,0,0)),shift(mul((2,1,0),u))))
H=add(H0,mul(ones(b),W))
t=add(mul(add(ones(c),shift(powers(c,C))),mul(H,H)),mul(powers(c,C),mul(H0,H0)))
D=s.Poly(4*(t[1]**2-t[0]*t[2]),a,z,b,c,B,C,domain='QQ')
def certify(name,expr,variables,writer):
    P=s.Poly(expr,*variables,domain='QQ')
    assert P.TC()>0 and min(P.coeffs())>0
    print(name,len(P.terms()),'positive coefficients; constant',P.TC())
    for mon,val in P.terms():
        writer.writerow([name,*([0]*(6-len(mon))),*mon,val])
if __name__=='__main__':
    import csv,json
    E=D.as_expr()
    assert D.degree(a)==2 and D.degree(z)==4 and E.coeff(z,0).coeff(a,2)==2
    def f(i):return E.subs({a:i,z:s.Rational(1,2**i)})
    def g(i):return E.subs({a:a+3+i,z:z/2**i})
    with (out/'convex.csv').open('w',newline='') as h:
        w=csv.writer(h)
        w.writerow(['expression','A','z','b','c','B','C','coefficient'])
        certify('D0',f(0),(b,c,B,C),w)
        for i in (1,2):
            certify(f'diff{i}',f(i+2)-2*f(i+1)+f(i),(b,c,B,C),w)
        certify('diff_tail',g(2)-2*g(1)+g(0),(a,z,b,c,B,C),w)
    with (out/'gap_poly.csv').open('w',newline='') as h:
        w=csv.writer(h)
        w.writerow(['a','z','b','c','B','C','coefficient'])
        for mon,val in D.terms():w.writerow([*mon,val])
    cases=json.loads((out/'grid.json').read_text())
    for row in cases:
        i,j=row['b'],row['c']
        vals=[[0]*3 for _ in range(5)]
        for (k,l,m,n,p,q),v in D.terms():
            vals[l][k]+=v*i**m*j**n*2**(p*i+q*j)
        assert row['P']==vals
    print('all',len(cases),'interpolated polynomials agree with symbolic D')
