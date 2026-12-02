"""Independent validation of agreement with first-crack times, including median uncertainty."""
import csv
from pathlib import Path
import numpy as np
from scipy.stats import binom,beta

ROOT=Path(__file__).resolve().parent
def median_info(a):
    a=np.sort(a);n=len(a)
    k=int(binom.ppf(.025/(2*16),n,.5))
    return np.median(a),a[k-1],a[-k]

def endpoints(x,lo,hi):
    a=np.unique(np.r_[lo,hi,x[(x>=lo)&(x<=hi)]])
    return np.r_[a,np.nextafter(a[a<hi],np.inf)]

def bounds(n,kmin,kmax):
    tail=.025/(2*16)
    return (beta.ppf(tail,kmin,n-kmin+1) if kmin else 0.,
            beta.ppf(1-tail,kmax+1,n-kmax) if kmax<n else 1.)

def summarize():
    rows=[]
    for L in (16,32,48,64):
        train=np.genfromtxt(ROOT/f'runs-{L}.csv',names=True,delimiter=',')
        f=ROOT/f'test-{L}.csv'
        if not f.exists():continue
        test=np.genfromtxt(f,names=True,delimiter=',');n=len(test)
        v=test['peak'];c,l,h=median_info(np.load(ROOT/f'calibration-{L}.npy'))
        cuts=endpoints(v,l,h)
        groups=[np.zeros(len(t),int) for t in (train,test)]
        for r in (2,3,4):
            t0=train[f'first{r}'];x=test[f'first{r}']
            cut,lo,hi=median_info(t0)
            xc=endpoints(x,lo,hi);order=np.argsort(x)
            counts=np.searchsorted(x[order],xc,side='left')
            mn=n;mx=0
            for a in cuts:
                y=v<a; prefixes=np.r_[0,np.cumsum(y[order])]
                matches=n-y.sum()-counts+2*prefixes[counts]
                mn=min(mn,matches.min());mx=max(mx,matches.max())
            a0=np.mean((x<cut)==(v<c));lb,ub=bounds(n,mn,mx)
            rows.append([L,n,str(r),a0,lb,ub])
            bins=np.quantile(t0,[1/3,2/3])
            for g,z in zip(groups,[t0,x]):g[:]=3*g+np.searchsorted(bins,z)
        # Fixed earlier timing terciles at each width, smoothed majority in 27 cells.
        gt,gv=groups
        pos=np.bincount(gt,weights=(train['peak']<c),minlength=27)
        cnt=np.bincount(gt,minlength=27)
        pred=(2*pos[gv]>cnt[gv])
        counts=[np.sum(pred==(v<a)) for a in cuts]
        lb,ub=bounds(n,min(counts),max(counts))
        rows.append([L,n,'combined',np.mean(pred==(v<c)),lb,ub])
    with (ROOT/'agreement.csv').open('w') as h:
        w=csv.writer(h);w.writerow(['L','n','rule','agreement','lower','upper']);w.writerows(rows)
    for a in rows:print(*a[:3],*(round(v,4) for v in a[3:]))
if __name__=='__main__':summarize()
