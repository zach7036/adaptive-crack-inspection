"""Compare recorded burn times, dual clusters and conductance to grounded direct solves."""
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from collect import Mesh, Trace, ROOT, one


def direct(L, sample):
    m = Mesh(L)
    rng = np.random.default_rng(np.random.SeedSequence([91805731, L, sample]))
    x = rng.random(m.M)
    tr = Trace(m)
    recorded = one(m,tr,sample)
    c = np.median(np.load(ROOT / f'calibration-{L}.npy'))
    B = np.zeros((m.M,m.N))
    boundary = np.zeros(m.M)
    for e, (a,b) in enumerate(zip(m.na, m.nb)):
        if a >= 0: B[e,a] += 1
        if b >= 0: B[e,b] -= 1
        boundary[e] = int(a == -2) - int(b == -2)
    live = np.ones(m.M, bool)
    voltage = 0.
    first = {}
    times,losses,clusters=[0.],[0.],[0]
    ix, jx = [],[]
    while True:
        H = B[live]
        potential = np.linalg.solve(H.T @ H, -H.T @ boundary[live])
        current = B @ potential + boundary
        cond = np.sum(current[live]**2)
        if cond < 1e-10:
            break
        active = live & (abs(current)>1.e-10)
        candidates = np.flatnonzero(active)
        e = candidates[np.argmin(x[active]/abs(current[active]))]
        voltage = max(voltage,x[e]/abs(current[e]))
        h,j = divmod(e,L)
        hface = h if h<L else h-L
        a = hface*L+j
        b = hface*L+((j-1)%L) if h<L else a+L
        ix.append(a);jx.append(b)
        adjacency = csr_matrix((np.ones(len(ix)),(ix,jx)),shape=(L*L,L*L))
        labels = connected_components(adjacency,directed=False)[1]
        largest = int(np.bincount(labels[ix]).max())
        for r in (4,6,8,12,16,L):
            if largest >= r: first.setdefault(r,voltage)
        losses[-1]=1-cond
        live[e]=False
        times.append(voltage);losses.append(1.);clusters.append(largest)
    assert np.isclose(recorded['V'],voltage,atol=1e-8)
    for r, v in first.items():
        assert np.isclose(recorded[f't{r}'],v,atol=1e-8)
    for pct in (80,90,95):
        k=np.searchsorted(times,pct*c/100)-1
        assert np.isclose(recorded[f'loss{pct}'],losses[k],atol=1e-8)
        assert recorded[f'cluster{pct}']==clusters[k]


if __name__=='__main__':
    for i in range(6): direct(16,i)
    print('Six complete paths agree with direct grounded solves and graph component counts.')
