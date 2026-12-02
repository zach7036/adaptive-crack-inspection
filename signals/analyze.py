"""Fit thresholds on even IDs, test on odd IDs, all labels at independent calibration cutoffs."""
import csv
from pathlib import Path
import numpy as np
from scipy.stats import binomtest
ROOT=Path(__file__).resolve().parent
def fit(x,y):
    best=(-1,None)
    for sign in (1,-1):
        z=sign*x
        levels=np.unique(np.r_[-np.inf,z,np.inf])
        for t in levels:
            n=np.sum((z<t)==y)
            if n>best[0]:best=(n,(sign,t))
    return best[1]
def main():
    timing=[];snap=[]
    for f in sorted(ROOT.glob('signals-*.csv')):
        L=int(f.stem.split('-')[1]);data=np.genfromtxt(f,delimiter=',',names=True)
        c=np.median(np.load(ROOT/f'calibration-{L}.npy'));v=data['V'];y=v<c
        train=(data['id'].astype(int)%2==0);test=~train
        for r in sorted(set([4,6,8,12,16,L])):
            t=data[f't{r}'];t0=np.median(t[train]);pred=t<t0
            timing.append(dict(L=L,r=r,n=int(test.sum()),agreement=(pred[test]==y[test]).mean(),terminal=(t[test]==v[test]).mean(),median=t0))
        for pct in (80,90,95):
            failed=v<pct*c/100;active=test&~failed
            for feat in ('loss','cluster'):
                x=data[feat+str(pct)]
                s,t=fit(x[train&~failed],y[train&~failed])
                pred=failed | (s*x<t);b=failed;wins=test&(pred==y)&(b!=y);losses=test&(pred!=y)&(b==y)
                w=int(wins.sum());l=int(losses.sum())
                snap.append(dict(L=L,pct=pct,feature=feat,n=int(test.sum()),live=int(active.sum()),status=(b[test]==y[test]).mean(),
                  accuracy=(pred[test]==y[test]).mean(),live_acc=(pred[active]==y[active]).mean(),live_status=(~y[active]).mean(),wins=w,losses=l,
                  p=binomtest(w,w+l,.5,alternative='greater').pvalue if w+l else 1.))
    for name,rows in [('timing',timing),('snapshot',snap)]:
        with (ROOT/f'{name}.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':main()
