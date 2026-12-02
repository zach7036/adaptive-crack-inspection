"""Familywise finite-sample intervals for the two larger-width study endpoints."""
import argparse
import csv
import math
from pathlib import Path

import numpy as np
from scipy.stats import beta, binom
from scipy.special import rel_entr
from scipy.optimize import brentq

ROOT=Path(__file__).resolve().parent
CALIBRATION=ROOT.parent/'signals'


def read(name,expected,start=0):
    data=np.genfromtxt(ROOT/name,delimiter=',',names=True)
    np.testing.assert_array_equal(data['id'],np.arange(start,start+expected))
    return data


def median_band(values,tail):
    k=int(binom.ppf(tail,len(values),.5))
    if k<1:
        return -np.inf,np.inf
    ordered=np.sort(values)
    return ordered[k-1],ordered[-k]


def endpoints(sample,interval):
    lo,hi=interval
    cuts=np.unique(np.r_[lo,hi,sample[(lo<=sample)&(sample<=hi)]])
    return np.r_[cuts,np.nextafter(cuts[cuts<hi],np.inf)]


def cp(n,lo,hi,tail):
    return (beta.ppf(tail,lo,n-lo+1) if lo else 0.,
            beta.ppf(1-tail,hi+1,n-hi) if hi<n else 1.)


def timing(L,n,confirmation=False):
    widths=1 if confirmation else 3
    data=read('confirm-128.csv',n,20000) if confirmation else read(f'width-{L}.csv',n)
    x,v=data['t16'],data['V']
    order=np.argsort(x)
    # Half the family error budget for 6 medians, half for 3 agreement intervals.
    nx=np.searchsorted(x[order],endpoints(x,median_band(x,.025/(4*widths))))
    mn,mx=n,0
    for b in endpoints(v,median_band(v,.025/(4*widths))):
        y=v<b
        counts=n-nx-y.sum()+2*np.r_[0,np.cumsum(y[order])][nx]
        mn,mx=min(mn,counts.min()),max(mx,counts.max())
    low,high=cp(n,mn,mx,.025/(2*widths))
    assert np.all((data['first_step']>=data['peak_step'])==(x==v))
    return dict(L=L,n=n,agreement=np.mean((x<np.median(x))==(v<np.median(v))),
                lower=low,upper=high,terminal=np.mean(x==v),median_ratio=np.median(x/v),
                median_t16=np.median(x),median_V=np.median(v))


def coupling(L):
    sig=CALIBRATION
    calibration=np.load(sig/f'calibration-{L}.npy')
    data=read(f'pairs-{L}.csv',600)
    n=len(data)
    median=np.median(calibration)
    # A simultaneous band for both global medians and all six flip probabilities.
    band=median_band(calibration,.025/(2*2))
    rows=[]
    for key in ('run','tile8','tile16'):
        B=(L*L)//4 if key=='run' else (L//int(key[4:]))**2
        null,plus=data['null'],data[key]
        cuts=endpoints(np.r_[null,plus],band)
        counts=[np.sum((null<b)!=(plus<b)) for b in cuts]
        low,high=cp(n,min(counts),max(counts),.025/(6*2))
        weak0,weak1=null<median,plus<median
        lb=-B*math.log2(1-max(0.,low-.20)/2)
        rows.append(dict(L=L,footprint=key,blocks=B,n=n,flip=np.mean(weak0!=weak1),
                         lower=low,upper=high,weak_after_only=np.mean(~weak0&weak1),
                         weak_before_only=np.mean(weak0&~weak1),query_lower_bound=math.ceil(lb)))
    return rows


def kl_interval(mean,n,tail):
    """Chernoff inversion for independent [0,1] observations."""
    target=-math.log(tail)/n
    def eq(q):
        return rel_entr(mean,q)+rel_entr(1.-mean,1.-q)-target
    if mean==0:
        return 0.,-math.expm1(-target)
    if mean==1:
        return math.exp(-target),1.
    return brentq(eq,0.,mean),brentq(eq,mean,1.)


def replica(L,n):
    a=read(f'replicas-{L}.csv',n)
    values=np.column_stack([a[f'{arm}{j}'] for arm in ('null','weak') for j in range(8)])
    calibration=np.load(CALIBRATION/f'calibration-{L}.npy')
    band=median_band(calibration,.025/(2*2))
    cuts=endpoints(values.ravel(),band)
    def match(c):
        return np.mean(1.-np.abs(1.-(values<c).sum(axis=1)/8))
    means=[match(c) for c in cuts]
    tail=.025/(2*2)
    lower=kl_interval(min(means),n,tail)[0]
    upper=kl_interval(max(means),n,tail)[1]
    factor=1-math.comb(16,8)/4**8
    delta_hi=min(1.,upper/factor)
    lower_cost=math.ceil(-L*L/4*math.log2(1-max(0.,lower-.2)/2))
    return dict(L=L,n=n,replicas_per_arm=8,matching_mean=match(np.median(calibration)),
                optimal_flip_lower=lower,optimal_flip_upper=delta_hi,query_lower_bound=lower_cost)


def save(name,rows):
    with (ROOT/name).open('w') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--directory',type=Path,default=ROOT,help='Simulation CSV input and summary output directory')
    ROOT=parser.parse_args().directory
    save('larger-width-results.csv',[timing(L,n) for L,n in ((80,800),(96,800),(128,400))])
    save('paired-results.csv',coupling(32)+coupling(64))

    save('confirmation-128-results.csv',[timing(128,1600,confirmation=True)])
    save('replica-results.csv',[replica(32,600),replica(64,1000)])
