"""Joint 95% coverage for the two fixed-size-16, width-64 confirmation analyses.

For true median cuts, the number of agreements has the binomial law. Union
bounds allow order-statistic bands and this binomial count on the same sample.
"""
from pathlib import Path
import csv
import numpy as np
from scipy.stats import beta, binom
from median_bounds import candidates

ROOT=Path(__file__).resolve().parent


def summarize(cal, test, label):
    alpha=.025
    x, v = test['t16'], test['V']
    def cuts(name):
        s=np.sort(cal[name])
        k=int(binom.ppf(alpha/8,len(s),.5))
        return candidates(test[name],s[k-1],s[-k])
    order=np.argsort(x)
    nx=np.searchsorted(x[order],cuts('t16'))
    n=len(x)
    lo,hi=n,0
    for b in cuts('V'):
        y=v<b
        overlaps=np.r_[0,np.cumsum(y[order])][nx]
        counts=n-nx-y.sum()+2*overlaps
        lo=min(lo,min(counts))
        hi=max(hi,max(counts))
    low=beta.ppf(alpha/4,lo,n-lo+1) if lo else 0.
    high=beta.ppf(1-alpha/4,hi+1,n-hi) if hi<n else 1.
    agreement=np.mean((x<np.median(cal['t16']))==(v<np.median(cal['V'])))
    return dict(method=label,n=n,agreement=agreement,low_count=lo,high_count=hi,lower=low,upper=high)


if __name__=='__main__':
    a=np.genfromtxt(ROOT/'confirm64.csv',names=True,delimiter=',')
    rows=[summarize(a[:600],a[600:],'split'),summarize(a,a,'all ranks')]
    with (ROOT/'confirmation_bounds.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    print(rows)
