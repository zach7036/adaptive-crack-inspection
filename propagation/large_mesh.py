"""Full voltage-driven fuse trajectory using sparse refactorization and rank-one updates."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

ROOT = Path(__file__).resolve().parent
SEED = 7419206


class Mesh:
    def __init__(self, L):
        if L<2:
            raise ValueError("Width must be at least two")
        self.L = L
        self.n = (L-1)*L
        # Include the two fixed potentials as the final two entries.
        nodes = np.vstack((np.full((1,L),self.n),np.arange(self.n).reshape(-1,L),
                           np.full((1,L),self.n+1)))
        self.a = np.r_[nodes[:-1].ravel(),nodes[1:-1].ravel()]
        self.b = np.r_[nodes[1:].ravel(),np.roll(nodes[1:-1],-1,axis=1).ravel()]

    def factor(self, live):
        a,b = self.a[live], self.b[live]
        i=np.r_[a,b,a,b]
        j=np.r_[a,b,b,a]
        values=np.repeat([1.,1.,-1.,-1.],len(a))
        inside=(i<self.n)&(j<self.n)
        A=coo_matrix((values[inside],(i[inside],j[inside])),shape=(self.n,self.n)).tocsc()
        rhs=np.bincount(i[(i<self.n)&(j==self.n+1)],minlength=self.n).astype(float)
        return splu(A,permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0), rhs

    def path(self, strength, block=32):
        a,b,n=self.a,self.b,self.n
        live=np.ones(len(a),bool)
        weights=1/strength
        W=np.zeros((block,n+2))
        denom=np.empty(block)
        dipole=np.zeros(n+2)
        for k in range(len(a)):
            j=k%block
            if j==0:
                factor,rhs=self.factor(live)
                potential=np.r_[factor.solve(rhs),0.,1.]
            drops=potential[a]-potential[b]
            score=np.abs(drops)*weights
            e=int(np.argmax(score))
            if np.max(np.abs(drops),where=live,initial=0.)<1e-9:
                return
            yield e,1./score[e]
            u,v=a[e],b[e]
            dipole[u]=1.;dipole[v]=-1.
            w=W[j]
            w[:n]=factor.solve(dipole[:n])
            dipole[u]=0.;dipole[v]=0.
            if j:
                w+=((W[:j,u]-W[:j,v])/denom[:j]) @ W[:j]
            denom[j]=1.-(w[u]-w[v])
            if denom[j]<1e-10:
                raise ArithmeticError('Unstable grounded deletion')
            potential+=w*(drops[e]/denom[j])
            live[e]=False
            weights[e]=0.
        raise ArithmeticError('Trajectory exhausted every edge')


def specimen(mesh, specimen_id, seed=SEED):
    L=mesh.L
    x=np.random.default_rng(np.random.SeedSequence([seed,L,specimen_id])).random(len(mesh.a))
    parent=list(range(L*L))
    mass=[0]*(L*L)
    def root(u):
        while u!=parent[u]:
            parent[u]=parent[parent[u]]
            u=parent[u]
        return u
    first=None
    voltage=0.
    for k,(edge,required) in enumerate(mesh.path(x),1):
        if required>voltage:
            voltage=required
            peak_step=k
        h,j=divmod(edge,L)
        if h<L:
            u,v=h*L+j,h*L+(j-1)%L
        else:
            u=(h-L)*L+j
            v=u+L
        u,v=root(u),root(v)
        if u!=v:
            if mass[u]<mass[v]:
                u,v=v,u
            parent[v]=u
            mass[u]+=mass[v]
        mass[u]+=1
        if first is None and mass[u]>=16:
            first=voltage
            first_step=k
    if first is None:
        raise ArithmeticError('Disconnected without a size-16 component')
    return dict(id=specimen_id,V=voltage,t16=first,first_step=first_step,peak_step=peak_step,burns=k)


_meshes={}


def worker(job):
    from fast import FastMesh
    L,i=job
    if L not in _meshes:
        _meshes[L]=FastMesh(L)
    return specimen(_meshes[L],i)


def run(L,n,workers,filename,start_id=0):
    with ProcessPoolExecutor(workers) as pool, filename.open('x') as f:
        writer=None
        for row in pool.map(worker,((L,i) for i in range(start_id,start_id+n)),chunksize=1):
            if writer is None:
                writer=csv.DictWriter(f,fieldnames=list(row),lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            f.flush()


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('width',type=int)
    parser.add_argument('specimens',type=int)
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--output',type=Path)
    parser.add_argument('--start-id',type=int,default=0)
    args=parser.parse_args()
    if args.width<16 or args.specimens<1 or args.workers<1 or args.start_id<0:
        parser.error("Use width >=16, positive count and workers, and nonnegative start ID")
    run(args.width,args.specimens,args.workers,args.output or ROOT/f'width-{args.width}.csv',args.start_id)
