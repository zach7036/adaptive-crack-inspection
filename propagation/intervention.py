"""Exact conditional pairs sharing their exterior, with three replacement footprints."""
from concurrent.futures import ProcessPoolExecutor
import argparse
import csv

import numpy as np
from scipy.stats import binom

from fast import FastMesh
from large_mesh import ROOT

_m={}


def strong(rng,n,u):
    """Uniform four-tuples conditional on at least one value exceeding u."""
    x=rng.random((n,4))
    bad=np.max(x,axis=1)<=u
    while bad.any():
        x[bad]=rng.random((bad.sum(),4))
        bad=np.max(x,axis=1)<=u
    return x


def pair(job):
    L,i=job
    if L not in _m:
        _m[L]=FastMesh(L)
    mesh=_m[L]
    rng=np.random.default_rng(np.random.SeedSequence([59341037,L,i]))
    n=L*L
    groups=n//4
    pi=-np.expm1(-np.log(2)/groups)
    u=pi**.25
    null=np.r_[strong(rng,groups,u).ravel(),rng.random(n-L)]
    # The unconditional probability of zero weak groups is exactly 1/2.
    count=int(binom.ppf(.5+.5*rng.random(),groups,pi))
    count=max(1,count)
    flagged=rng.choice(groups,size=count,replace=False)
    # Draw one positive specimen's conditional coordinates for all three patches.
    positive=np.r_[strong(rng,groups,u).ravel(),rng.random(n-L)]
    positive[:n].reshape(-1,4)[flagged]=u*rng.random((count,4))
    def voltage(x):
        return max(v for _,v in mesh.path(x))
    out={'id':i,'changed_runs':count,'null':voltage(null)}
    changed=np.zeros(len(null),bool)
    changed[:n].reshape(-1,4)[flagged]=True
    out['run']=voltage(np.where(changed,positive,null))
    for s in (8,16):
        changed[:]=False
        vt=changed[:n].reshape(L,L)
        ht=changed[n:].reshape(L-1,L)
        for g in flagged:
            h,j=divmod(4*int(g),L)
            h0=h//s*s
            j0=j//s*s
            vt[h0:h0+s,j0:j0+s]=True
            ht[h0:h0+s,j0:j0+s]=True
        out[f'tile{s}']=voltage(np.where(changed,positive,null))
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('width',type=int,choices=[32,64])
    p.add_argument('n',type=int)
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--output',type=str)
    args=p.parse_args()
    from pathlib import Path
    path=Path(args.output) if args.output else ROOT/f'pairs-{args.width}.csv'
    with ProcessPoolExecutor(args.workers) as pool,path.open('x') as f:
        writer=None
        for row in pool.map(pair,((args.width,i) for i in range(args.n))):
            if writer is None:
                writer=csv.DictWriter(f,fieldnames=list(row),lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            f.flush()
