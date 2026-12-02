"""Physical burn path and a pilot run independent of all validation specimens."""
import ctypes
from pathlib import Path
import numpy as np
from engine import Mesh,I,D,ROOT
lib=ctypes.CDLL(str(ROOT/'libfuse.so'))
run=lib.simulate_w
run.argtypes=[ctypes.c_int]*2+[I,I,D,D,D,D,D,ctypes.c_int,D,ctypes.c_void_p,I,D,I]
run.restype=ctypes.c_double

class Trace:
    def __init__(self,mesh):
        self.m=mesh
        self.W=np.empty((mesh.M,mesh.N))
        self.dj=np.empty(mesh.M); self.x=np.empty(mesh.N)
        self.alive=np.empty(mesh.M,'b');self.order=np.empty(mesh.M,np.int32)
        self.need=np.empty(mesh.M);self.info=np.empty(3,np.int32)
    def run(self,t):
        m=self.m
        def p(a,T):return a.ctypes.data_as(T)
        v=run(m.N,m.M,p(m.na,I),p(m.nb,I),p(t,D),p(m.Ginv0,D),p(m.x0,D),
            p(self.W,D),p(self.dj,D),m.M,p(self.x,D),self.alive.ctypes.data,p(self.order,I),p(self.need,D),p(self.info,I))
        n,peak,status=self.info
        if status or not 1<=peak<=n:raise RuntimeError(self.info)
        return v,self.order[:n],np.maximum.accumulate(self.need[:n]),int(peak)

def cal_task(task):
    L,n,j=task;m=Mesh(L);tr=Trace(m);a=[]
    for i in range(j,n,6):
        t=np.random.default_rng(np.random.SeedSequence([6348194,L,i])).random(m.M)
        a.append((i,tr.run(t)[0]))
    return a
if __name__=='__main__':
    import sys
    from concurrent.futures import ProcessPoolExecutor
    L,n=map(int,sys.argv[1:])
    with ProcessPoolExecutor(6) as pool:
        v=[x for a in pool.map(cal_task,[(L,n,j) for j in range(6)]) for x in a]
    np.save(ROOT/f'calibration-{L}.npy',[x[1] for x in sorted(v)])
