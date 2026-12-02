"""Random fuse network on an L x L square mesh (periodic left-right, bus bars top and bottom)."""
import ctypes, os
import numpy as np

_here = os.path.dirname(os.path.abspath(__file__))
_lib = ctypes.CDLL(os.path.join(_here, "libfuse.so"))
_dp = ctypes.POINTER(ctypes.c_double)
_ip = ctypes.POINTER(ctypes.c_int)
_cp = ctypes.POINTER(ctypes.c_char)
_ucp = ctypes.POINTER(ctypes.c_ubyte)
_lib.simulate.restype = ctypes.c_double
_lib.simulate.argtypes = [ctypes.c_int, ctypes.c_int, _ip, _ip, _dp, _dp, _dp, _dp, _dp, _dp, _cp, _ip, _dp, _ip]
_lib.simulate_batch.restype = None
_lib.simulate_batch.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, _ip, _ip, _dp, _dp, _dp, _dp, _ip, _ip]
_lib.simulate_batch_w.restype = None
_lib.simulate_batch_w.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, _ip, _ip, _dp, _dp, _dp, _dp, _ip, _ip, _ucp]
_lib.simulate_expo.restype = ctypes.c_double
_lib.simulate_expo.argtypes = [ctypes.c_int, ctypes.c_int, _ip, _ip, _dp, _dp, _dp, _dp, _ucp, _ip]
_lib.simulate_batch_flags.restype = None
_lib.simulate_batch_flags.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, _ip, _ip, _dp, _dp, _dp, _dp, _ucp]


class Mesh:
    def __init__(self, L):
        self.L = L
        N = (L - 1) * L
        self.N = N

        def nid(r, c):
            if r == 0:
                return -1
            if r == L:
                return -2
            return (r - 1) * L + (c % L)

        na, nb, vert = [], [], []
        for r in range(L):            # vertical bonds, rows r -> r+1
            for c in range(L):
                na.append(nid(r, c)); nb.append(nid(r + 1, c)); vert.append(1)
        for r in range(1, L):         # horizontal bonds on interior rows
            for c in range(L):
                na.append(nid(r, c)); nb.append(nid(r, c + 1)); vert.append(0)
        self.na = np.array(na, dtype=np.int32)
        self.nb = np.array(nb, dtype=np.int32)
        self.vert = np.array(vert, dtype=bool)
        self.M = len(na)
        G = np.zeros((N, N))
        b = np.zeros(N)
        for a, c in zip(na, nb):
            if a >= 0 and c >= 0:
                G[a, a] += 1; G[c, c] += 1; G[a, c] -= 1; G[c, a] -= 1
            else:
                i = a if a >= 0 else c
                o = c if a >= 0 else a
                G[i, i] += 1
                if o == -2:
                    b[i] += 1
        self.G0 = G
        self.b0 = b
        self.Ginv0 = np.ascontiguousarray(np.linalg.inv(G))
        self.x0 = np.ascontiguousarray(self.Ginv0 @ b)

    def run(self, thr, detail=False):
        thr = np.ascontiguousarray(thr, dtype=np.float64)
        N, M = self.N, self.M
        work = np.empty(N * N); xw = np.empty(N); ww = np.empty(N)
        alive = ctypes.create_string_buffer(M)
        order = np.empty(M, dtype=np.int32); vneed = np.empty(M)
        info = np.zeros(3, dtype=np.int32)
        V = _lib.simulate(N, M, self.na.ctypes.data_as(_ip), self.nb.ctypes.data_as(_ip),
                          thr.ctypes.data_as(_dp), self.Ginv0.ctypes.data_as(_dp), self.x0.ctypes.data_as(_dp),
                          work.ctypes.data_as(_dp), xw.ctypes.data_as(_dp), ww.ctypes.data_as(_dp),
                          ctypes.cast(alive, _cp), order.ctypes.data_as(_ip), vneed.ctypes.data_as(_dp),
                          info.ctypes.data_as(_ip))
        if detail:
            k = int(info[0])
            return V, order[:k].copy(), vneed[:k].copy(), info.copy()
        return V

    def batch(self, thr, stats=False):
        thr = np.ascontiguousarray(thr, dtype=np.float64)
        n = thr.shape[0]
        out = np.empty(n)
        npk = np.empty(n, dtype=np.int32); nbn = np.empty(n, dtype=np.int32)
        _lib.simulate_batch(n, self.N, self.M, self.na.ctypes.data_as(_ip), self.nb.ctypes.data_as(_ip),
                            thr.ctypes.data_as(_dp), self.Ginv0.ctypes.data_as(_dp), self.x0.ctypes.data_as(_dp),
                            out.ctypes.data_as(_dp), npk.ctypes.data_as(_ip), nbn.ctypes.data_as(_ip))
        if stats:
            return out, npk, nbn
        return out

    def batch_flags(self, thr):
        thr = np.ascontiguousarray(thr, dtype=np.float64)
        n = thr.shape[0]
        out = np.empty(n)
        flags = np.empty((n, self.M), dtype=np.uint8)
        _lib.simulate_batch_flags(n, self.N, self.M, self.na.ctypes.data_as(_ip), self.nb.ctypes.data_as(_ip),
                                  thr.ctypes.data_as(_dp), self.Ginv0.ctypes.data_as(_dp), self.x0.ctypes.data_as(_dp),
                                  out.ctypes.data_as(_dp), flags.ctypes.data_as(_ucp))
        return out, flags

    def fast(self, thr, stats=False, flags=False):
        """Fast batch (rank-one corrections applied on demand). Same results as batch()."""
        thr = np.ascontiguousarray(thr, dtype=np.float64)
        n = thr.shape[0]
        out = np.empty(n)
        npk = np.empty(n, dtype=np.int32); nbn = np.empty(n, dtype=np.int32)
        fl = np.empty((n, self.M), dtype=np.uint8) if flags else None
        _lib.simulate_batch_w(n, self.N, self.M, self.na.ctypes.data_as(_ip), self.nb.ctypes.data_as(_ip),
                              thr.ctypes.data_as(_dp), self.Ginv0.ctypes.data_as(_dp), self.x0.ctypes.data_as(_dp),
                              out.ctypes.data_as(_dp), npk.ctypes.data_as(_ip), nbn.ctypes.data_as(_ip),
                              fl.ctypes.data_as(_ucp) if flags else None)
        if flags:
            return out, fl
        if stats:
            return out, npk, nbn
        return out

    def exposure(self, thr):
        """One run; returns failure voltage, per-fuse exposure, burned code (0 no, 1 before peak, 2 after), info."""
        thr = np.ascontiguousarray(thr, dtype=np.float64)
        expo = np.empty(self.M); burned = np.empty(self.M, dtype=np.uint8); info = np.zeros(3, dtype=np.int32)
        V = _lib.simulate_expo(self.N, self.M, self.na.ctypes.data_as(_ip), self.nb.ctypes.data_as(_ip),
                               thr.ctypes.data_as(_dp), self.Ginv0.ctypes.data_as(_dp), self.x0.ctypes.data_as(_dp),
                               expo.ctypes.data_as(_dp), burned.ctypes.data_as(_ucp), info.ctypes.data_as(_ip))
        return V, expo, burned, info
