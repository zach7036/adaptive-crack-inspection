"""Direct sparse Dirichlet solves for slits at a bus and in the middle row."""
import csv
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "propagation"))
from large_mesh import Mesh


def solve(mesh, live):
    lu, rhs = mesh.factor(live)
    potential = np.r_[lu.solve(rhs), 0., 1.]
    return np.where(live, mesh.L*(potential[mesh.b]-potential[mesh.a]), 0.)


def measure(mesh, layer):
    L = mesh.L
    live = np.ones(len(mesh.a), bool)
    j0 = np.r_[np.ones(L**2), np.zeros(L*(L-1))]
    prev = None
    rows = []
    for m in range(L//4+1):
        j = solve(mesh, live)
        energy = np.dot(j-j0, j-j0)
        np.testing.assert_allclose(energy, L**2-np.dot(j,j), atol=1e-7, rtol=1e-9)
        edge = layer*L+m
        tip = j[edge]
        if prev is not None:
            old_j, old_energy, old_tip = prev
            change = energy-old_energy
            np.testing.assert_allclose(change, np.dot(j-old_j,j-old_j), atol=1e-7)
            assert old_tip**2-1e-8 <= change <= 4*old_tip**2+1e-8
            assert tip >= old_tip-1e-8
            half = m//2
            assert energy >= half*(half+1)/2-1e-8
        if m in (1,2,4,8,16,32):
            rows.append(dict(width=L,row=layer,length=m,energy=energy,tip=tip,
                             energy_per_m2=energy/m**2,tip_per_sqrt_m=tip/np.sqrt(m)))
        prev = j, energy, tip
        live[edge] = False
    return rows


if __name__ == "__main__":
    rows = []
    for L in (32,64,128):
        mesh = Mesh(L)
        for layer in (0,L//2):
            rows.extend(measure(mesh, layer))
    with (HERE/"slit-check.csv").open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print("Checked", 2*sum(L//4+1 for L in (32,64,128)), "electrical states.")
