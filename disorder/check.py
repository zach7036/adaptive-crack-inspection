"""Independent enumerations of placement, budget and electronic calculations."""
from itertools import product
from pathlib import Path
import sys

import numpy as np

from analyze import fraction, weights
from compare import fixed_times, physical_time, VV, VH
from torus import TorusMesh


def brute_scores(v, h):
    L = len(v)
    results = []
    for vr, hr in ((L,0),(L//2,L//2)):
        times = []
        for y, x in product(range(vr), range(L)):
            t = v[y,x]
            q = v[y,(x+1)%L]
            times.append(max(min(t,q), max(t,q)/VV))
            for dy, dx in product((0,1), (0,-1)):
                row = (y+dy)%L
                if row < hr:
                    times.append(max(t, h[row,(x+dx)%L]/VH))
        results.append(L*min(times))
    return results


def reference_time(mesh, t):
    # Re-factor at every burn. Record dual orientations by endpoint incidence
    # and search all pairs of edges in the accumulated damage.
    L = mesh.L
    faces = []
    peak = 0.
    for e,v,_,_ in mesh.path(t, block=1):
        peak = max(v,peak)
        y,x = divmod(int(e),L)
        pair = {(y,x),(y,(x-1)%L)} if y<L else {(y-L,x),((y-1)%L,x)}
        if any(pair & previous for previous in faces):
            return peak
        faces.append(pair)
    raise AssertionError("No connected pair")


if __name__ == "__main__":
    rng = np.random.default_rng(17983)
    for b in (.5, 1., 2.):
        for _ in range(10):
            mesh = TorusMesh(8)
            v,h = rng.random((2,8,8))**(1/b)
            t = np.r_[v.ravel(),h.ravel()]
            np.testing.assert_allclose(fixed_times(v,h), brute_scores(v,h), rtol=1e-14)
            np.testing.assert_allclose(physical_time(mesh,t),reference_time(mesh,t),rtol=1e-9)
        A,B = weights(b)
        for m in range(81):
            best = max((A*v+B*min(v,m-v))/(A+B)/40
                       for v in range(max(0,m-40), min(40,m)+1))
            # The continuous optimum may split the odd read in two.
            gap = fraction(b,m/40,False)-best
            assert -1e-12 <= gap <= 1/40
            if m%2 == 0:
                assert abs(gap) < 1e-12
    print("30 independent survey and direct-solve checks; 243 finite budget enumerations passed.")
