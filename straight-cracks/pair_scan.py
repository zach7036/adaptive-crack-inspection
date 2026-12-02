"""Finite-width check at the asymptotic 90% pair budget. Exact same-row pair response."""
from pathlib import Path
import csv
import numpy as np
ROOT=Path(__file__).resolve().parent

def row_factors(L):
    m=np.arange(1,L);x=2*np.pi*np.arange(L)/L
    wave=np.sin(np.pi*np.arange(L+1)[:,None]*m/L)*np.sqrt(2/L)
    weights=np.diff(wave,axis=0)**2
    res=1/(4*np.sin(np.pi*m[:,None]/(2*L))**2+4*np.sin(x/2)**2)
    p0=weights@res.mean(axis=1);p1=weights@(res*np.cos(x)).mean(axis=1)
    return 1+p1/(1-p0)

def scan(X,p,factors,Q):
    L=len(X);seen=np.zeros_like(X,dtype=bool);left=Q
    for h,t in enumerate(X):
        for j in range(0,L,2):
            if left==0:return False
            seen[h,j]=True;left-=1
            if t[j]>p*factors[h]:continue
            for k in ((j-1)%L,(j+1)%L):
                if not seen[h,k]:
                    if left==0:return False
                    seen[h,k]=True;left-=1
                if min(t[j],t[k])<=p and max(t[j],t[k])<=p*factors[h]:return True
    return False

def run():
    results=[]
    for L in (16,32,48,64):
        if not (ROOT/f'test-{L}.csv').exists():continue
        train=np.genfromtxt(ROOT/f'runs-{L}.csv',names=True,delimiter=',')
        test=np.genfromtxt(ROOT/f'test-{L}.csv',names=True,delimiter=',')
        c=np.median(train['first2']);p=c/L;factor=row_factors(L)
        Q=int(np.floor(np.log2(5/3)*L*L/2));correct=np.zeros(3,int)
        for row in test:
            i=int(row['id'])
            X=np.random.default_rng(np.random.SeedSequence([61825143,L,i])).random(L*L).reshape(L,L)
            t=np.roll(X,-1,axis=1)
            legal=(np.minimum(X,t)<=p)&(np.maximum(X,t)<=p*factor[:,None])
            labels=[scan(X,p,factor,Q),np.any(legal[:Q//L]),np.any(legal[:(2*Q)//L])]
            correct+=np.asarray(labels)==(row['first2']<c)
        results.append([L,len(test),Q,*list(correct/len(test))])
    with (ROOT/'scan.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['L','n','Q','adaptive','fixed_rows_Q','fixed_rows_2Q']);w.writerows(results)
    print(results)
if __name__=='__main__':run()
