"""Build the proof's dual flow on a finite torus, including a cut crossing its seam."""
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "symmetry"))
from torus import TorusMesh


def competitor(vcut, hcut):
    L = len(vcut)
    k = int(vcut.sum()+hcut.sum())
    # A dual horizontal edge ends at (y,x) and crosses the vertical fuse (y,x).
    marks = (vcut.astype(int) + np.roll(vcut,-1,axis=1)
             + hcut.astype(int) + np.roll(hcut,-1,axis=0))
    y,x = np.indices((L,L))
    distances = []
    for cy,cx in zip(*np.nonzero(marks)):
        dy,dx = abs(y-cy),abs(x-cx)
        distances.extend([np.minimum(dy,L-dy)+np.minimum(dx,L-dx)]*marks[cy,cx])
    distances = np.stack(distances)
    good = np.ones((L,L),bool)
    for r in range(1,2*k+1):
        good &= 4*(distances<=r).sum(axis=0) < r
    assert good.any()
    # Min-plus relaxation for h=phi-x, with zero initial cost at each good node.
    h = np.where(good,0,4*L*L)
    for _ in range(L*L):
        new = np.minimum.reduce((h, np.roll(h,1,axis=1)+2*(~vcut)-1,
                                 np.roll(h+2*(~vcut),-1,axis=1)+1,
                                 np.roll(h,1,axis=0)+2*(~hcut),
                                 np.roll(h+2*(~hcut),-1,axis=0)))
        if np.array_equal(new,h):
            break
        h = new
    else:
        raise ArithmeticError("Dual extension did not stabilize")
    assert np.all(h[good]==0)
    v = 1+h-np.roll(h,1,axis=1)
    t = np.roll(h,1,axis=0)-h
    assert np.all(v[vcut]==0) and np.all(t[hcut]==0)
    assert max(abs(v).max(),abs(t).max()) <= 2
    assert np.all(v-np.roll(v,1,axis=0)+t-np.roll(t,1,axis=1)==0)
    return np.r_[v.ravel(),t.ravel()]


def main():
    L = 96
    mesh = TorusMesh(L)
    n = L*L
    j0 = np.r_[np.ones(n),np.zeros(n)]
    rng = np.random.default_rng(324115)
    masks = [np.r_[np.arange(5), n-1, L-1], np.array([n-1,0,n,2*n-1])]
    masks.extend(rng.choice(2*n,size=k,replace=False) for k in (2,4,6,8) for _ in range(4))
    for mask in masks:
        cut = np.zeros(2*n,bool)
        cut[mask] = True
        j = competitor(*cut.reshape(2,L,L))
        live = ~cut
        factor,rhs = mesh.factor(live)
        potential = L*factor.solve(rhs)
        actual = np.where(live, j0 + potential[mesh.a]-potential[mesh.b], 0.)
        np.testing.assert_allclose(np.sum((j-j0)**2),
                                   np.sum((actual-j0)**2)+np.sum((j-actual)**2),
                                   rtol=1e-9,atol=1e-8)
    print(f"{len(masks)} damaged tori passed dual feasibility and projection-energy checks.")


if __name__ == "__main__":
    main()
