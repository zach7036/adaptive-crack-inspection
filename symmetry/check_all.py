"""Exact and numerical verification for torus dynamics, cut protection, and symmetry bounds."""
from fractions import Fraction as Q
from itertools import product
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from torus import TorusMesh, shift_torus


def exact_solve_linear(A, b):
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = next(r for r in range(col, n) if M[r][col] != 0)
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for r in range(col + 1, n):
            if M[r][col] != 0:
                f = M[r][col] / pv
                for c in range(col, n + 1):
                    M[r][c] -= f * M[col][c]
    x = [Q(0)] * n
    for r in range(n - 1, -1, -1):
        s = M[r][n] - sum(M[r][c] * x[c] for c in range(r + 1, n))
        x[r] = s / M[r][r]
    return x


def check_torus_exact_replay():
    """Compare TorusMesh floating-point trajectory against exact rational arithmetic at L=5."""
    L = 5
    mesh = TorusMesh(L)
    rng = np.random.default_rng(np.random.SeedSequence([20261203, 1, L]))
    # Rational strengths with exact binary representation (denominator 2^12).
    numer = rng.integers(1, 4096, size=2 * L * L)
    t_float = numer / 4096.0
    t_exact = [Q(int(k), 4096) for k in numer]

    fp_steps = list(mesh.path(t_float))
    cond_loss = sum(ie * ie / d for _, _, ie, d in fp_steps)
    assert abs(cond_loss - 1.0) < 1e-12, f"Conductance loss mismatch: {cond_loss}"

    # Exact rational replay
    n = L * L
    live = set(range(2 * n))
    a, b = mesh.a.tolist(), mesh.b.tolist()
    w0 = [Q(1, L) if e < n else Q(0) for e in range(2 * n)]
    exact_order = []
    max_diff = 0.0
    for step_idx in range(2 * n):
        lap = [[Q(0)] * n for _ in range(n)]
        rhs = [Q(0)] * n
        lap[0][0] = Q(1)
        for e in live:
            u, v = a[e], b[e]
            lap[u][u] += 1
            lap[v][v] += 1
            lap[u][v] -= 1
            lap[v][u] -= 1
            if w0[e]:
                rhs[v] += w0[e]
                rhs[u] -= w0[e]
        psi = exact_solve_linear(lap, rhs)
        assert psi[0] == 0
        currents = {e: w0[e] + psi[a[e]] - psi[b[e]] for e in live}
        # Verify Kirchhoff's current law at every vertex including gauge vertex 0
        div = [Q(0)] * n
        for e, cur in currents.items():
            div[a[e]] += cur
            div[b[e]] -= cur
        assert all(d == 0 for d in div)
        nonzero = [(t_exact[e] / abs(cur), e) for e, cur in currents.items() if cur != 0]
        if not nonzero:
            break
        req, winner = min(nonzero)
        exact_order.append(winner)
        fp_e, fp_req, _, _ = fp_steps[step_idx]
        assert fp_e == winner, f"Burn mismatch at step {step_idx}: {fp_e} vs {winner}"
        max_diff = max(max_diff, abs(fp_req - float(req)))
        live.remove(winner)

    assert len(exact_order) == len(fp_steps)
    assert max_diff < 1e-12
    print(f"Exact rational torus replay (L={L}, {len(exact_order)} burns): "
          f"max voltage diff = {max_diff:.3e}, conductance sum = {cond_loss:.15f}")


def check_torus_invariance_and_protection():
    """Check 2D shift invariance, conductance conservation, and cut-protection on torus."""
    rng = np.random.default_rng(np.random.SeedSequence([20261203, 2]))
    for L in (8, 15, 24):
        mesh = TorusMesh(L)
        x = rng.random(2 * L * L)
        v0 = mesh.peak_voltage(x)
        for dy, dx in ((1, 0), (0, 3), (L // 2, L - 1)):
            v1 = mesh.peak_voltage(shift_torus(x, L, dy, dx))
            assert abs(v1 - v0) < 1e-11, f"Shift invariance failed: {v0} vs {v1}"

    # Check local cut-protection certificate on 40 complete torus trajectories
    safe_total = 0
    max_cond_err = 0.0
    for L, count in ((15, 25), (24, 15)):
        mesh = TorusMesh(L)
        y, x = np.indices((L, L))
        # Every vertex on the torus is interior with 4 incident edges:
        # vertical up (y,x), vertical down (y-1,x), horiz right (y,x), horiz left (y,x-1).
        stars = np.stack(
            (
                y * L + x,
                ((y - 1) % L) * L + x,
                L * L + y * L + x,
                L * L + y * L + (x - 1) % L,
            ),
            axis=-1,
        ).reshape(-1, 4)
        for i in range(count):
            t = np.random.default_rng(np.random.SeedSequence([20261203, 3, L, i])).random(2 * L * L)
            local = t[stars]
            safe = np.unique(stars[2 * local > local.sum(axis=-1, keepdims=True)])
            steps = list(mesh.path(t))
            burns = [e for e, _, _, _ in steps]
            cond = sum(ie * ie / d for _, _, ie, d in steps)
            max_cond_err = max(max_cond_err, abs(cond - 1.0))
            assert not np.intersect1d(burns, safe).size
            safe_total += len(safe)
    # Check torus turn-bound exponent alpha = 1/160
    alpha = 1 / 160
    ent = -alpha * math.log(alpha) - (1 - alpha) * math.log(1 - alpha) + alpha * math.log(2)
    decay = math.log(24 / 23)
    assert ent < decay
    print(f"Torus invariance & protection PASSED: {safe_total} certified fuses survived across 40 runs, "
          f"max |sum dC - 1| = {max_cond_err:.3e}, turn rate {ent:.6f} < {decay:.6f}")


def check_sharpness_identities():
    """Verify exact random-mapping combinatorial identities by exhaustive enumeration (N=2..5)
    and test the O(sqrt(N)) adaptive cycle-winner predictor on N=100, 1000, 10000."""
    # 1. Exact enumeration for N = 2, 3, 4, 5
    for N in (2, 3, 4, 5):
        cycle_size_counts = [0] * (N + 1)
        u0_comp_counts = [0] * (N + 1)
        for mapping in product(range(N), repeat=N):
            # Find all cycle vertices and component sizes
            comp_of = [-1] * N
            in_cycle = [False] * N
            cid = 0
            for start in range(N):
                if comp_of[start] != -1:
                    continue
                seen = {}
                cur = start
                path = []
                while cur not in seen and comp_of[cur] == -1:
                    seen[cur] = len(path)
                    path.append(cur)
                    cur = mapping[cur]
                if comp_of[cur] == -1:
                    for v in path[seen[cur]:]:
                        in_cycle[v] = True
                    label = cid
                    cid += 1
                else:
                    label = comp_of[cur]
                for v in path:
                    comp_of[v] = label
            c_total = sum(in_cycle)
            cycle_size_counts[c_total] += 1
            if in_cycle[0]:
                m = sum(1 for v in range(N) if comp_of[v] == comp_of[0])
                u0_comp_counts[m] += 1

        total = N ** N
        # Verify Pr(|C_all| = k) = (N! / (N-k)!) * k / N^(k+1)
        for k in range(1, N + 1):
            exact_p = Q(math.factorial(N) * k, math.factorial(N - k) * N ** (k + 1))
            assert Q(cycle_size_counts[k], total) == exact_p
        # Verify Pr(0 in C_all, |T(0)| = m) = C(N-1, m-1) * m^(m-1) * (N-m)^(N-m) / N^N
        for m in range(1, N + 1):
            exact_p = Q(math.comb(N - 1, m - 1) * (m ** (m - 1)) * ((N - m) ** (N - m)), total)
            assert Q(u0_comp_counts[m], total) == exact_p
    print("Exact random-mapping identities PASSED for N = 2, 3, 4, 5 (exhaustive).")

    # 2. Verify O(sqrt(N)) adaptive algorithm empirically at N = 100, 1000, 10000
    rng = np.random.default_rng(20261203)
    for N in (100, 1000, 10000):
        K = 25
        trials = 400
        correct = 0
        total_q = 0
        for _ in range(trials):
            f = rng.integers(0, N, size=N)
            # Identify true cycle vertices via in-degree peeling (exact O(N))
            indeg = np.bincount(f, minlength=N)
            queue = list(np.flatnonzero(indeg == 0))
            alive = np.ones(N, dtype=bool)
            head = 0
            while head < len(queue):
                u = queue[head]
                head += 1
                alive[u] = False
                v = int(f[u])
                indeg[v] -= 1
                if indeg[v] == 0:
                    queue.append(v)
            cycle_verts = np.flatnonzero(alive)
            w = rng.random(N)
            bits = rng.integers(0, 2, size=N)
            u_star = int(cycle_verts[np.argmax(w[cycle_verts])])
            y_true = int(bits[u_star])

            # Adaptive O(sqrt(N)) algorithm
            visited = set()
            seen_cycles = set()
            starts = rng.integers(0, N, size=K)
            for s in starts:
                cur = int(s)
                local = {}
                path = []
                while cur not in visited and cur not in local:
                    local[cur] = len(path)
                    path.append(cur)
                    cur = int(f[cur])
                if cur in local:
                    seen_cycles.update(path[local[cur]:])
                visited.update(path)
            u_hat = max(seen_cycles, key=lambda u: w[u])
            if int(bits[u_hat]) == y_true:
                correct += 1
            total_q += len(visited)
        print(f"Sharpness predictor N={N:5d} (K={K}): acc={correct/trials:.4f}, "
              f"mean_queries={total_q/trials:.1f} ({(total_q/trials)/math.sqrt(N):.2f}*sqrt(N))")


if __name__ == "__main__":
    check_torus_exact_replay()
    check_torus_invariance_and_protection()
    check_sharpness_identities()
