"""Trace connected dual damage, timestamps and conductance without extra solver calls."""
from concurrent.futures import ProcessPoolExecutor
import argparse,csv
import numpy as np
from trace import Mesh,Trace,ROOT

def one(m,tr,i):
    L=m.L;c=np.median(np.load(ROOT/f'calibration-{L}.npy'))
    x=np.random.default_rng(np.random.SeedSequence([91805731,L,i])).random(m.M)
    v,order,load,peak=tr.run(x);n=len(order)
    # Magnitude of the voltage drop at burn k equals t/required voltage.
    loss=np.r_[0.,np.cumsum((x[order]/tr.need[:n])**2/tr.dj[:n])]
    if abs(loss[-1]-1)>1e-6:raise RuntimeError('conductance identity')
    parent=list(range(L*L));size=[0]*(L*L)
    def root(a):
        while parent[a]!=a:
            parent[a]=parent[parent[a]];a=parent[a]
        return a
    record=np.zeros(n+1,int)
    for k,edge in enumerate(order):
        h,j=divmod(int(edge),L)
        if h<L:a=h*L+(j-1)%L;b=h*L+j
        else:a=(h-L)*L+j;b=a+L
        a=root(a);b=root(b)
        if a!=b:
            if size[a]<size[b]:a,b=b,a
            parent[b]=a;size[a]+=size[b]
        size[a]+=1;record[k+1]=max(record[k],size[a])
    assert record[-1]>=L
    row=dict(id=i,V=v,premax=record[peak-1])
    for r in [4,6,8,12,16,L]:
        k=np.searchsorted(record,r)
        row[f't{r}']=load[k-1]
    for pct in [80,90,95]:
        z=np.searchsorted(load,c*pct/100)
        row[f'loss{pct}']=loss[z];row[f'cluster{pct}']=record[z]
    return row

def work(t):
    L,n,j,w=t;m=Mesh(L);tr=Trace(m)
    return [one(m,tr,i) for i in range(j,n,w)]
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('L',type=int);p.add_argument('n',type=int);p.add_argument('--workers',type=int,default=4)
    a=p.parse_args()
    with ProcessPoolExecutor(a.workers) as ex:
        rows=[b for g in ex.map(work,[(a.L,a.n,j,a.workers) for j in range(a.workers)]) for b in g]
    with (ROOT/f'signals-{a.L}.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(sorted(rows,key=lambda a:a['id']))
