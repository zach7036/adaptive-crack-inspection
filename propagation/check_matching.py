"""Exact rational checks for the replica bracket and the rare-block hit formula."""
from fractions import Fraction as F
from math import comb


def mass(n,p,j):
    return comb(n,j)*p**j*(1-p)**(n-j)


def run():
    for k in (1,2,4,8):
        factor=1-F(comb(2*k,k),4**k)
        for a in range(9):
            for b in range(9):
                q0,q1=F(a,8),F(b,8)
                optimal=1-abs(1-q0-q1)
                finite=sum(mass(k,q0,i)*mass(k,q1,j)*(1-abs(1-F(i+j,k)))
                           for i in range(k+1) for j in range(k+1))
                assert factor*optimal<=finite<=optimal
                if q0==q1==F(1,2): assert finite==factor*optimal
    for B in (2,4,8):
        p=F(1,4)
        for m in range(B+1):
            miss=sum(F(comb(B-m,k),comb(B,k))*mass(B,p,k) for k in range(1,B+1)
                     if k<=B-m)/(1-(1-p)**B)
            assert 1-miss==(1-(1-p)**m)/(1-(1-p)**B)
    print('324 exact finite-replica comparisons and 17 exact hit probabilities checked.')


if __name__=='__main__':
    run()
