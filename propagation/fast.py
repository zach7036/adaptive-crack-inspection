"""Sparse triangular factor and checked interface for the compiled trajectory solver."""
from ctypes import CDLL, c_int
from pathlib import Path

import numpy as np
from numpy.ctypeslib import ndpointer
from scipy.sparse import diags

from large_mesh import Mesh

ROOT=Path(__file__).resolve().parent


class FastMesh(Mesh):
    def __init__(self,L):
        super().__init__(L)
        lu,_=self.factor(np.ones(len(self.a),bool))
        if not np.array_equal(lu.perm_r,lu.perm_c):
            raise ArithmeticError('Expected a symmetric permutation')
        permutation=np.r_[lu.perm_r,self.n,self.n+1]
        self.edge_a=permutation[self.a].astype(np.int32)
        self.edge_b=permutation[self.b].astype(np.int32)
        D=lu.U.diagonal()
        if min(D)<=0:
            raise ArithmeticError('Expected positive pivots')
        chol=(lu.L @ diags(np.sqrt(D))).tocsc()
        chol.sort_indices()
        self.cols,self.rows,self.values=chol.indptr,chol.indices,chol.data
        if not np.array_equal(self.rows[self.cols[:-1]],np.arange(self.n)):
            raise ArithmeticError('Invalid Cholesky diagonals')
        ints=ndpointer(dtype=np.int32,ndim=1,flags='C_CONTIGUOUS')
        reals=ndpointer(dtype=np.float64,ndim=1,flags='C_CONTIGUOUS')
        self.solve=CDLL(str(ROOT/'trajectory.so')).burn_path
        self.solve.argtypes=[c_int,c_int,ints,ints,ints,ints,reals,reals,ints,reals]
        self.solve.restype=c_int

    def path(self,strength):
        m=len(self.a)
        strength=np.ascontiguousarray(strength,dtype=np.float64)
        if strength.shape!=(m,) or not np.all((strength>0)&(strength<=1)):
            raise ValueError('Expected one strength in (0,1] per fuse')
        order=np.empty(m,np.int32)
        need=np.empty(m,float)
        count=self.solve(self.n,m,self.edge_a,self.edge_b,self.cols,self.rows,self.values,
                         strength,order,need)
        if count<=0:
            raise ArithmeticError(f'Invalid trajectory status {count}')
        return zip(order[:count],need[:count])
