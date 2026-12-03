"""Exact rational replay of an interior shield on a 7-by-7 cylinder (requires SymPy)."""
from itertools import pairwise

from sympy import Matrix, Rational as Q, zeros


def lattice(width):
    bottom = (0, 0)
    top = (width, 0)
    def node(y, x):
        return (y, 0 if y in (0, width) else x % width)
    edges = {}
    for y in range(width):
        for x in range(width):
            edges["v", y, x] = node(y,x), node(y+1,x)
    for y in range(1, width):
        for x in range(width):
            edges["h", y, x] = node(y,x), node(y,x+1)
    return edges, bottom, top


def currents(edges, live, bottom, top):
    nodes = sorted({u for e in live for u in edges[e]} - {bottom, top})
    index = {u: i for i, u in enumerate(nodes)}
    lap, rhs = zeros(len(nodes)), zeros(len(nodes), 1)
    for e in live:
        u, v = edges[e]
        for a, b in ((u,v),(v,u)):
            if a not in index:
                continue
            i = index[a]
            lap[i,i] += 1
            if b in index:
                lap[i,index[b]] -= 1
            elif b == top:
                rhs[i] += 1
    # Fraction-free integer linear solve, followed by exact rational division.
    num, den = lap.to_DM().solve_den(rhs.to_DM())
    potential = dict(zip(nodes, Matrix(num.to_Matrix()) / int(den)))
    potential.update({bottom: 0, top: 1})
    return {e: abs(potential[edges[e][0]] - potential[edges[e][1]]) for e in live}


def main():
    width, center, length = 7, 3, 3
    edges, bottom, top = lattice(width)
    seed = [("v",center,x) for x in range(1,length+1)]
    tips = [("v",center,x) for x in (0,length+1)]
    guards = [e for _,y,x in tips for e in
              (("v",y+1,x), ("h",y+1,(x-1)%width), ("h",y+1,x))]
    t = {e: Q(3,4) for e in edges}
    t.update({e: Q(16+i, 16*10**8) for i,e in enumerate(seed)})
    t.update({e: Q(12+i, 12*10**4) for i,e in enumerate(guards)})
    live = set(edges)
    order, applied = [], []
    cutoff = Q(1,2)
    while True:
        drop = currents(edges, live, bottom, top)
        choices = [(t[e]/drop[e], e) for e in sorted(live) if drop[e]]
        required, e = min(choices)
        if required > cutoff:
            break
        applied.append(max([required] + applied[-1:]))
        live.remove(e)
        order.append(e)
        if len(order) == length:
            seed_only = currents(edges, live, bottom, top)
    assert set(order[:length]) == set(seed)
    assert set(order[length:]) <= set(guards)
    assert all(a <= b for a,b in pairwise(applied))
    assert all(seed_only[e] > 0 and drop[e] == 0 for e in tips)
    assert any(drop["v", center, x] > 0 for x in range(width) if ("v", center, x) in live)
    print("Burn order:", order)
    print("Tip currents at unit voltage after seed:", [seed_only[e] for e in tips])
    print("Final tip currents:", [drop[e] for e in tips])
    print("Peak applied voltage through last guard:", applied[-1])
    print("Next required voltage:", required)


if __name__ == "__main__":
    main()
