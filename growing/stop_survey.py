"""Early-stopping inspection on the archived independent straight-crack cohorts."""
import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "straight-cracks"


def factors(L, r):
    modes = np.arange(1,L)
    waves = np.sqrt(2/L)*np.sin(np.pi*np.arange(L+1)[:,None]*modes/L)
    horizontal = 2*np.pi*np.arange(L)/L
    green = 1/(4*np.sin(np.pi*modes[:,None]/(2*L))**2 + 4*np.sin(horizontal/2)**2)
    kernel = np.diff(waves,axis=0)**2 @ np.fft.ifft(green,axis=1).real[:,:r]
    d = np.abs(np.arange(r)[:,None]-np.arange(r))
    response = np.ones((L, 2**r, r))
    for h in range(L):
        transfer = kernel[h,d]
        for mask in range(1,2**r-1):
            subset = np.flatnonzero((mask >> np.arange(r)) & 1)
            missing = np.linalg.solve(np.eye(len(subset))-transfer[np.ix_(subset,subset)],
                                      np.ones(len(subset)))
            response[h,mask] += transfer[:,subset] @ missing
    return response


def closure(t, p, response):
    mask = 0
    while True:
        nxt = mask
        for i,val in enumerate(t):
            if val <= p*response[mask,i]:
                nxt |= 1<<i
        if nxt == (1<<len(t))-1:
            return True
        if nxt == mask:
            return False
        mask = nxt


def inspect(x, r, p, table, max_factor, nrows):
    L = len(x)
    reads = 0
    for h in range(nrows):
        cache = {}
        def read(c):
            nonlocal reads
            c %= L
            if c not in cache:
                cache[c] = x[h,c]
                reads += 1
            return cache[c]
        for c in range(0,L,r):
            if read(c) > p*max_factor[h]:
                continue
            for start in range(c-r+1,c+1):
                values = [read(start+i) for i in range(r)]
                if closure(values, p, table[h]):
                    return True, reads
    return False, reads


def summarize():
    rows = []
    for L in (16,32,48,64):
        train, test = (np.genfromtxt(SOURCE/f"{kind}-{L}.csv",names=True,delimiter=",")
                       for kind in ("runs","test"))
        nrows = round(L*np.log2(5/3))
        for r in (2,3,4):
            cutoff = np.median(train[f"first{r}"])
            table = factors(L,r)
            # Monotonicity maximizes a live reading with all its competitors removed.
            cap = np.max([table[:,(2**r-1) ^ (1<<i), i] for i in range(r)],axis=0)
            correct, queries = [], []
            for record in test:
                rng = np.random.default_rng(np.random.SeedSequence([61825143,L,int(record['id'])]))
                x = rng.random((L,L))
                label, q = inspect(x,r,cutoff/L,table,cap,nrows)
                correct.append(label == (record[f"first{r}"] < cutoff))
                queries.append(q)
            rows.append(dict(width=L,length=r,specimens=len(test),rows_surveyed=nrows,
                             calibration_cutoff=cutoff,accuracy=np.mean(correct),
                             mean_reads=np.mean(queries),mean_per_L2_over_r=r*np.mean(queries)/L**2))
    return rows


if __name__ == "__main__":
    rows = summarize()
    with (HERE/"stopping-check.csv").open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
