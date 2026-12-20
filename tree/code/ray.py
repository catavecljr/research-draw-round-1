"""Compute the normalized gap with A=a-25, z=2**(-a)."""
import sympy as s
import tree,csv
A,z=s.symbols('A z')
a=A+25
u=(1,a/2,a*(a-1)/8)
v=(z,z*a,z*a*(a-1)/2)
W=tree.add(tree.mul((1,1,0),u),v)
H0=tree.mul((8,12,6),tree.add(tree.mul((1,1,0),v),tree.shift(tree.mul((2,1,0),u))))
H=tree.add(H0,tree.mul((1,3,3),W))
T=tree.add(tree.mul((1,20,38),tree.mul(H,H)),tree.mul((16,32,24),tree.mul(H0,H0)))
D=s.Poly(s.expand(tree.gap(T)),z,A)
print(D.as_expr())
(tree.out/'identity.txt').write_text(str(D.as_expr())+'\n')
with (tree.out/'ray.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['a','gap','normalized_gap'])
    for i in range(81):
        gap=tree.gap(tree.top(i,3,4,3,i))
        assert D.eval({A:i-25,z:s.Rational(1,2**i)})*16**i==gap
        assert (gap<0)==(9<=i<=24) and gap!=0
        w.writerow([i,gap,gap/16**i])
print('identity cross-check 0..80 OK')
