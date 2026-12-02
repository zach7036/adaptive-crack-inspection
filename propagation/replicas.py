"""Independent strong and weak fills of a common specimen exterior."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from fast import FastMesh
from intervention import strong

ROOT=Path(__file__).resolve().parent
_meshes={}


def simulate(job):
    L,i=job
    if L not in _meshes:
        _meshes[L]=FastMesh(L)
    mesh=_meshes[L]
    rng=np.random.default_rng(np.random.SeedSequence([2951806,L,i]))
    n=L*L
    J=n//4
    p=-np.expm1(-np.log(2)/J)
    u=p**.25
    k=rng.binomial(J,p)
    while not k:
        k=rng.binomial(J,p)
    flags=rng.choice(J,size=k,replace=False)
    x=np.r_[strong(rng,J,u).ravel(),rng.random(n-L)]
    vertical=x[:n].reshape(J,4)
    out={'id':i,'runs':k}
    for j in range(8):
        vertical[flags]=strong(rng,k,u)
        out[f'null{j}']=max(v for _,v in mesh.path(x))
        vertical[flags]=u*rng.random((k,4))
        out[f'weak{j}']=max(v for _,v in mesh.path(x))
    return out


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('width',type=int,choices=[32,64])
    parser.add_argument('n',type=int)
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    path=args.output or ROOT/f'replicas-{args.width}.csv'
    with ProcessPoolExecutor(args.workers) as pool,path.open('x') as f:
        writer=None
        for row in pool.map(simulate,((args.width,i) for i in range(args.n))):
            if writer is None:
                writer=csv.DictWriter(f,fieldnames=row,lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            f.flush()
