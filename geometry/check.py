"""Check the conditional estimators, geometry indexing and electrical certificates."""
from fractions import Fraction as F
from itertools import product
from math import comb, log

import numpy as np

from analyze import ROOT, effects, heldout
import experiment
from fast import FastMesh
from large_mesh import Mesh


def check_scores():
    for bits in product((0, 1), repeat=4):
        motif, shell, both, interaction = effects(np.array(bits))
        assert (motif+shell-both)/2 == interaction
        assert min(motif, shell) >= interaction
    for k in (2, 4, 8):
        a, b = np.indices((k+1, k+1))
        values = heldout(a, b, k)
        for i,j in product(range(k+1), repeat=2):
            zeros = [1]*i + [0]*(k-i)
            ones = [1]*j + [0]*(k-j)
            loss = 0
            for x,y in product(zeros, ones):
                train = i+j-x-y
                loss += x+y if train < k-1 else 2-x-y if train > k-1 else 1
            assert values[i,j] == loss/k**2
        if k == 8:
            assert values.max() == 1.5
        for p,q in product((F(0), F(1,4), F(1,2), F(3,4), F(1)), repeat=2):
            low, high = F(0), F(0)
            for i,j in product(range(k+1), repeat=2):
                prob = (comb(k,i)*p**i*(1-p)**(k-i)
                        *comb(k,j)*q**j*(1-q)**(k-j))
                low += prob*(1-abs(1-F(i+j,k)))
                high += prob*F(values[i,j])
            assert low <= 1-abs(1-p-q) <= high


def dual_components(width, edges):
    marked = []
    for edge in edges:
        y,x = divmod(int(edge), width)
        ends = {(y,x), (y,(x-1)%width)} if y < width else {(y-width,x), (y-width+1,x)}
        other = [block for block in marked if not block.isdisjoint(ends)]
        marked = [block for block in marked if block.isdisjoint(ends)]
        marked.append(ends.union(*other))
    return len(marked)


def check_geometry():
    shapes = experiment.layout(32)
    for name, mat in shapes.items():
        assert len(np.unique(mat)) == mat.size
        assert all(dual_components(32, row) == (3 if name == "disconnected" else 1)
                   for row in mat)
    experiment._cache[32] = Mesh(32), shapes
    replay = experiment.specimen(32, 0)
    ref = np.genfromtxt(ROOT/"geometry-32.csv", delimiter=",", names=True)[0]
    diffs = [abs(replay[c]-ref[c]) for c in ref.dtype.names]
    assert max(diffs) < 1e-8
    print("Maximum voltage discrepancy in twelve independently solved arms:", max(diffs))


def check_protection():
    count = 0
    for width in (15, 32):
        mesh = FastMesh(width)
        interior = np.arange(mesh.n).reshape(-1, width)
        y,x = np.indices(interior.shape)
        stars = np.stack((y*width+x,(y+1)*width+x,width**2+y*width+x,
                          width**2+y*width+(x-1)%width), axis=-1)
        for i in range(25):
            rng = np.random.default_rng(np.random.SeedSequence([95866,width,i]))
            t = rng.random(len(mesh.a))
            local = t[stars]
            safe = np.unique(stars[2*local > local.sum(axis=-1,keepdims=True)])
            burns = [e for e,_ in mesh.path(t)]
            assert not np.intersect1d(burns, safe).size
            count += len(safe)
    alpha = 1/400
    rate = -alpha*log(alpha)-(1-alpha)*log(1-alpha)+alpha*log(2)
    assert rate < log(24/23)/2
    print("Certified surviving fuses across 50 complete trajectories:", count)


if __name__ == "__main__":
    check_scores()
    check_geometry()
    check_protection()
