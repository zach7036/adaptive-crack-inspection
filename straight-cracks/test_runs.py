"""First applied voltage at which a horizontal run of 2, 3, or 4 vertical burns exists."""
import argparse,csv
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from trace import Trace
from engine import Mesh,ROOT

def work(task):
    L,n,j,w=task;m=Mesh(L);tr=Trace(m);out=[]
    for i in range(j,n,w):
        rng=np.random.default_rng(np.random.SeedSequence([61825143,L,i]))
        x=rng.random(m.M);peak,order,loads,_=tr.run(x)
        when=np.full(m.M,np.inf);when[order]=loads
        arr=when[:L*L].reshape(L,L);a=arr.copy();first=[]
        for k in range(2,5):
            a=np.maximum(a,np.roll(arr,1-k,axis=1));first.append(np.min(a))
        out.append([i,peak,*first])
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('L',type=int);p.add_argument('n',type=int);p.add_argument('--workers',type=int,default=4)
    z=p.parse_args()
    with ProcessPoolExecutor(z.workers) as ex:
        rows=[x for a in ex.map(work,[(z.L,z.n,j,z.workers) for j in range(z.workers)]) for x in a]
    with (ROOT/f'test-{z.L}.csv').open('w') as f:
        q=csv.writer(f);q.writerow(['id','peak','first2','first3','first4']);q.writerows(sorted(rows))
