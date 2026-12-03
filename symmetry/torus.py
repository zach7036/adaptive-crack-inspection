"""Exact voltage-driven random fuse trajectory on the bi-periodic L-by-L torus.

Twisted periodic boundary condition: unit cohomology 1-form omega^0 equal to 1/L
on every vertical edge and 0 on every horizontal edge. Every positive-current
deletion preserves connectivity of the surviving graph (a bridge carries zero
current by Kirchhoff's current law), so pinning a single gauge vertex suffices
throughout the entire trajectory up to disconnection.
"""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu


class TorusMesh:
    def __init__(self, L):
        if L < 3:
            raise ValueError("Width must be at least three")
        self.L = L
        self.n = L * L
        grid = np.arange(self.n).reshape(L, L)
        va = grid.ravel()
        vb = np.roll(grid, -1, axis=0).ravel()
        ha = grid.ravel()
        hb = np.roll(grid, -1, axis=1).ravel()
        self.a = np.r_[va, ha]
        self.b = np.r_[vb, hb]
        self.omega = np.r_[np.full(self.n, 1.0 / L), np.zeros(self.n)]

    def factor(self, live):
        a, b = self.a[live], self.b[live]
        w = self.omega[live]
        # Pin vertex 0 with a unit diagonal gauge entry; on a connected graph with
        # zero-sum divergence this enforces psi[0] = 0 without altering any current.
        i = np.r_[a, b, a, b, 0]
        j = np.r_[a, b, b, a, 0]
        vals = np.r_[np.repeat([1.0, 1.0, -1.0, -1.0], len(a)), 1.0]
        A = coo_matrix((vals, (i, j)), shape=(self.n, self.n)).tocsc()
        rhs = np.bincount(b, weights=w, minlength=self.n) - np.bincount(
            a, weights=w, minlength=self.n
        )
        return splu(A, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0), rhs

    def path(self, strength, block=32):
        """Yield (edge, required_voltage, live_current, schur_denom) until disconnection."""
        a, b, w0, n = self.a, self.b, self.omega, self.n
        m = len(a)
        strength = np.asarray(strength, dtype=np.float64)
        if strength.shape != (m,) or not np.all((strength > 0) & (strength <= 1)):
            raise ValueError("Expected one strength in (0,1] per fuse")
        live = np.ones(m, dtype=bool)
        inv_t = 1.0 / strength
        W = np.zeros((block, n))
        denom = np.empty(block)
        dipole = np.zeros(n)
        for k in range(m):
            j = k % block
            if j == 0:
                lu, rhs = self.factor(live)
                psi = lu.solve(rhs)
            currents = w0 + psi[a] - psi[b]
            abs_i = np.abs(currents)
            score = abs_i * inv_t
            if np.max(abs_i, where=live, initial=0.0) < 1e-9:
                return
            e = int(np.argmax(score))
            ie = float(currents[e])
            u, v = int(a[e]), int(b[e])
            dipole[u] = 1.0
            dipole[v] = -1.0
            vec = W[j]
            vec[:] = lu.solve(dipole)
            dipole[u] = 0.0
            dipole[v] = 0.0
            if j:
                vec += ((W[:j, u] - W[:j, v]) / denom[:j]) @ W[:j]
            d = 1.0 - (vec[u] - vec[v])
            if d < 1e-10:
                raise ArithmeticError(f"Unstable toroidal deletion at step {k} (denom={d})")
            denom[j] = d
            yield e, 1.0 / float(score[e]), ie, float(d)
            psi += vec * (ie / d)
            live[e] = False
            inv_t[e] = 0.0
        raise ArithmeticError("Trajectory exhausted every edge")

    def peak_voltage(self, strength):
        return max(req for _, req, _, _ in self.path(strength))


def shift_torus(x, L, dy, dx):
    """Apply 2D translation (y, x) -> (y + dy, x + dx) mod L to edge strengths."""
    v = np.roll(x[: L * L].reshape(L, L), shift=(dy, dx), axis=(0, 1)).ravel()
    h = np.roll(x[L * L :].reshape(L, L), shift=(dy, dx), axis=(0, 1)).ravel()
    return np.r_[v, h]
