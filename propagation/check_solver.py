"""Compare entire deletion sequences, not just the final voltages."""
from pathlib import Path
import sys

import numpy as np

from fast import FastMesh
from large_mesh import Mesh, SEED, specimen

ROOT=Path(__file__).resolve().parent


def compare(L,fast,reference,label):
    actual=list(fast)
    expected=list(reference)
    if [e for e,_ in actual]!=[e for e,_ in expected]:
        raise AssertionError(f'Differing burn order for {label}, width {L}')
    a=np.array([v for _,v in actual])
    b=np.array([v for _,v in expected])
    np.testing.assert_allclose(a,b,rtol=2e-8,atol=2e-9)
    return len(a),np.max(np.abs(a-b))


def run():
    sys.path.insert(0,str(ROOT.parent/'signals'))
    from trace import Trace,Mesh as PublishedMesh
    for L,count in ((16,8),(32,4),(64,2)):
        m=FastMesh(L)
        tr=Trace(PublishedMesh(L))
        comparisons=[]
        for i in range(count):
            x=np.random.default_rng(np.random.SeedSequence([SEED,L,77000+i])).random(len(m.a))
            _,order,_,_=tr.run(x)
            comparisons.append(compare(L,m.path(x),zip(order,tr.need[:len(order)]),'published'))
        print('Published solver',L,'specimens',count,'burns',sum(k for k,_ in comparisons),
              'maximum voltage difference',max(d for _,d in comparisons),flush=True)
    for L in (80,96,128):
        x=np.random.default_rng(np.random.SeedSequence([SEED,L,85000])).random((2*L-1)*L)
        print('Sparse refactorization',L,compare(L,FastMesh(L).path(x),Mesh(L).path(x),'refactor'),flush=True)
    m=FastMesh(64)
    records=np.genfromtxt(ROOT.parent/'signals'/'confirm64.csv',delimiter=',',names=True)
    for row in records[::120]:
        # Published confirmation used a separate seed namespace.

        fresh=specimen(m,int(row['id']),seed=91805731)
        np.testing.assert_allclose([fresh['V'],fresh['t16']],[row['V'],row['t16']],rtol=2e-8)
    print('Matched 10 archived width-64 initiation and failure voltages.',flush=True)


if __name__=='__main__':
    run()
