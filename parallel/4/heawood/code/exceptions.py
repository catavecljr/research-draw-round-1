from search import OUT,coeff,groups,np,comb,csv
import json
data=json.loads((OUT/'summary.json').read_text())
pairs={9:(301283,317642),12:(354139,318299)}
def main():
    log=[]
    sets={r:[np.ones(len(groups[r]),bool) for _ in range(8)] for r in pairs}
    polys={}
    for j in range(3,9):
        A=coeff(j)
        for r,(a,b) in pairs.items():
            g=groups[r]
            polys[f'{r},{j}']=[int(y[a]-y[b]) for y in A]
            print(r,j,polys[f'{r},{j}'])
            for z,i in enumerate([a,b]):
                X=np.stack([y[i]-y[g] for y in A]).astype(np.int64)
                for s in range(j+1):
                    diff=sum(comb(j-t,s)*X[t] for t in range(j-s+1))
                    sets[r][z] &= diff>=0
                    sets[r][4+z] &= diff==0
                    if s==0: sets[r][6+z] &= diff==0
                    if z==0 and j<=6: sets[r][2] &= diff==0
                    if z==1 and j==8: sets[r][3] &= diff==0
                    log.append([r,i,j,s,int(diff.min()),int((diff<0).sum()),int((diff==0).sum())])
        del A
    masks={}
    for r,(va,vb,near,far,ea,eb,qa,qb) in sets.items():
        print(r,'A B both neither near far',va.sum(),vb.sum(),(va&vb).sum(),(~(va|vb)).sum(),near.sum(),far.sum())
        print('neither',groups[r][~(va|vb)][:8])
        assert (va|vb).all() and np.array_equal(ea,qa) and np.array_equal(eb,qb)
        print('identical polynomials A and B',ea.sum(),eb.sum())
        masks[f'cover{r}']=va.astype(np.uint8)+2*vb.astype(np.uint8)
        masks[f'A{r}']=groups[r][ea]
        masks[f'B{r}']=groups[r][eb]
    np.savez_compressed(OUT/'cover.npz',**masks)
    with (OUT/'exception_checks.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['r','candidate','j','power_q_minus_1','min_gap','negative','equal']);w.writerows(log)
    (OUT/'differences.json').write_text(json.dumps(polys,indent=1))
if __name__=='__main__':main()
