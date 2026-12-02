"""Fast cutoff labels, exposures and one-coordinate constant-label intervals."""
from pathlib import Path
import ctypes as ct
import numpy as np
from fuse import Mesh

ROOT=Path(__file__).resolve().parent
lib=ct.CDLL(str(ROOT/'libsigned.so'))
I=ct.POINTER(ct.c_int);D=ct.POINTER(ct.c_double);B=ct.POINTER(ct.c_ubyte)
lib.cutoff_batch.argtypes=[ct.c_int]*3+[I,I,D,D,D,ct.c_double,B,D,B,D,D,D]
lib.cutoff_batch.restype=ct.c_int
def ptr(a,typ):return None if a is None else a.ctypes.data_as(typ)
def simulate(m,t,c,mode='label'):
    if mode=='history':
        return stopped_history(m,t,c)
    t=np.ascontiguousarray(t,dtype='float64');n=len(t);y=np.empty(n,np.uint8)
    lo=np.empty_like(t) if mode in ('interval','exposure','trace') else None
    hi=np.empty_like(t) if mode=='interval' else None
    burned=np.empty(t.shape,np.uint8) if mode in ("damage","trace") else None
    conductance=np.empty(n) if mode in ("damage","trace") else None
    status=lib.cutoff_batch(n,m.N,m.M,ptr(m.na,I),ptr(m.nb,I),ptr(t,D),ptr(m.Ginv0,D),ptr(m.x0,D),
                            c,ptr(y,B),ptr(lo,D),ptr(burned,B),ptr(hi,D),ptr(conductance,D),None)
    if status==0 and mode=="damage":return y,burned.astype(bool),conductance
    if status:raise RuntimeError('cutoff calculation failed')
    if mode=='trace':return y,burned.astype(bool),lo,conductance
    if hi is not None:
        if np.min(hi-lo)<=0 or np.max(lo-t)>1e-8 or np.max(t-hi)>1e-8:raise RuntimeError('invalid interval')
        return y,lo,hi
    return (y,lo) if lo is not None else y

def cutoff(L):return float(np.median(np.load(ROOT/f'calibration-{L}.npy')))

def stopped_history(m,t,c):
    t=np.ascontiguousarray(t,dtype='float64')
    n=len(t);label=np.empty(n,np.uint8);h=np.empty_like(t);b=np.empty(t.shape,np.uint8);curr=np.empty_like(t)
    status=lib.cutoff_batch(n,m.N,m.M,ptr(m.na,I),ptr(m.nb,I),ptr(t,D),ptr(m.Ginv0,D),ptr(m.x0,D),c,ptr(label,B),ptr(h,D),ptr(b,B),None,None,ptr(curr,D))
    if status:raise RuntimeError('Failed to obtain history')
    return label,b.astype(bool),h,curr
