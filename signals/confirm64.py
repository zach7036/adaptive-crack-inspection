"""Independent confirmation at L=64 for the single preselected connected size 16."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.stats import binom, beta
from collect import one, Mesh, Trace, ROOT
from median_bounds import candidates


def work(job):
    worker, count = job
    mesh = Mesh(64)
    trace = Trace(mesh)
    return [one(mesh, trace, i) for i in range(10000 + worker, 11200, count)]


def report():
    fresh = np.genfromtxt(ROOT / 'confirm64.csv', delimiter=',', names=True)
    train, test = fresh[:600], fresh[600:]
    assert train['id'][-1] == 10599 and test['id'][0] == 10600
    tcal = train['t16']
    vcal = train['V']
    def cuts(sample, values):
        s = np.sort(sample)
        k = int(binom.ppf(.025/4, len(s), .5))
        return candidates(values, s[k-1], s[-k])
    t, v = test['t16'], test['V']
    counts = [sum((t < a) == (v < b)) for a in cuts(tcal,t) for b in cuts(vcal,v)]
    n = len(test)
    point = np.mean((t < np.median(tcal)) == (v < np.median(vcal)))
    lo = beta.ppf(.0125, min(counts), n-min(counts)+1)
    hi = beta.ppf(.9875, max(counts)+1, n-max(counts))
    record = dict(n=n, agreement=point, lower=lo, upper=hi,
                  terminal=np.mean(t==v), median_t=np.median(tcal), median_v=np.median(vcal))
    with (ROOT / 'confirm_summary.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=record);w.writeheader();w.writerow(record)
    print(record)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--workers', type=int, default=6)
    p.add_argument('--analyze-only', action='store_true')
    args=p.parse_args()
    if not args.analyze_only:
        with ProcessPoolExecutor(args.workers) as pool:
            jobs = [(w, args.workers) for w in range(args.workers)]
            data = [r for chunk in pool.map(work, jobs) for r in chunk]
        with (ROOT / 'confirm64.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader()
            w.writerows(sorted(data,key=lambda r:r['id']))
    report()
