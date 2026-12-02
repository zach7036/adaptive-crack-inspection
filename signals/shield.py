"""Construct and replay one open-set witness of complete tip shielding."""
import numpy as np
from collect import Mesh, Trace


def check(L=25, r=9):
    m = Mesh(L)
    B = np.zeros((m.M,m.N))
    boundary = np.zeros(m.M)
    for e,(a,b) in enumerate(zip(m.na,m.nb)):
        if a >= 0: B[e,a] += 1
        if b >= 0: B[e,b] -= 1
        boundary[e] = int(a==-2)-int(b==-2)
    def current(missing):
        keep=np.ones(m.M,bool)
        keep[list(missing)]=False
        H=B[keep]
        potential=np.linalg.solve(H.T@H,-H.T@boundary[keep])
        return B@potential+boundary
    h = (L-1)//2
    start=(L-r)//2
    tips=[h*L+start-1, h*L+start+r]
    slit={h*L+j for j in range(start,start+r)}
    anchor=h*L+start+r//2
    deleted=set(slit)
    for tip in tips:
        j=tip%L
        deleted.update([(h-1)*L+j, L*L+(h-1)*L+j-1, L*L+(h-1)*L+j])
    missing=set(deleted)
    drops=current(missing)
    keep=np.ones(m.M,bool);keep[list(missing)]=False
    cond=np.sum(drops[keep]**2)
    assert max(abs(drops[tips]))<1e-11 and cond>=(L-r-2)/L-1e-11
    order=[]
    while len(missing)>1:
        drops=current(missing)
        edge=max(sorted(missing-{anchor}),key=lambda e:abs(drops[e]))
        assert abs(drops[edge])>1e-10
        missing.remove(edge);order.append(edge)
    removal=list(reversed(order+[anchor]))
    strengths=np.full(m.M,.9)
    for j in reversed(range(len(removal))):
        drops=abs(current(set(removal[:j])))
        upcoming=removal[j+1:]
        cutoff=.25
        for f in upcoming:
            if drops[f]>1e-13: cutoff=min(cutoff,strengths[f]/drops[f])
        strengths[removal[j]]=min(.2,.5*cutoff*drops[removal[j]])
    tr=Trace(m);v,path,load,_=tr.run(strengths)
    assert list(path[:len(removal)])==removal
    assert load[len(removal)-1]<.25 and load[len(removal)]>.25
    print(f'L={L} r={r} conductance={cond:.8f} max_tip_drop={max(abs(current(deleted)[tips])):.3g}')
    print('deletion order',removal)


if __name__ == '__main__':
    check()
