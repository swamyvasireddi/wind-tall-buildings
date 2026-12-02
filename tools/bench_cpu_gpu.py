#!/usr/bin/env python3
"""CPU vs GPU benchmark relevant to CFD: dense GEMM (FP64/FP32), memory bandwidth, and a
3-D Poisson conjugate-gradient solve (the pressure equation is the dominant cost in CFD)."""
import time, os, json, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
import cupy as cp, cupyx.scipy.sparse as csp, cupyx.scipy.sparse.linalg as cspla
R = {}
def t_gpu(f, n=3):
    f(); cp.cuda.Device().synchronize(); t = time.perf_counter()
    for _ in range(n): f()
    cp.cuda.Device().synchronize(); return (time.perf_counter() - t)/n
def t_cpu(f, n=3):
    f(); t = time.perf_counter()
    for _ in range(n): f()
    return (time.perf_counter() - t)/n
free, total = cp.cuda.Device().mem_info
R['gpu'] = cp.cuda.runtime.getDeviceProperties(0)['name'].decode()
R['gpu_mem_GB'] = dict(total=round(total/1e9, 2), free=round(free/1e9, 2))
N = 4096
for dt, lab in [(np.float64, 'FP64'), (np.float32, 'FP32')]:
    A = np.random.rand(N, N).astype(dt); B = np.random.rand(N, N).astype(dt)
    tc = t_cpu(lambda: A @ B, 2)
    Ag, Bg = cp.asarray(A), cp.asarray(B)
    tg = t_gpu(lambda: Ag @ Bg, 3)
    fl = 2*N**3
    R[f'GEMM_{lab}_GFLOPS'] = dict(cpu=round(fl/tc/1e9, 1), gpu=round(fl/tg/1e9, 1))
# memory bandwidth (copy)
n = 100_000_000
a = np.ones(n); b = np.empty_like(a)
tc = t_cpu(lambda: np.copyto(b, a), 3)
ag = cp.ones(n); bg = cp.empty_like(ag)
tg = t_gpu(lambda: cp.copyto(bg, ag), 5)
R['copy_bandwidth_GBs'] = dict(cpu=round(2*8*n/tc/1e9, 1), gpu=round(2*8*n/tg/1e9, 1))
del a, b, ag, bg
# 3-D Poisson, 7-point, 100^3 = 1e6 unknowns, CG 300 iterations (FP64 and FP32)
m = 100
e = np.ones(m); T = sp.diags([-e[:-1], 2*e, -e[:-1]], [-1, 0, 1])
I = sp.identity(m)
L = (sp.kron(sp.kron(T, I), I) + sp.kron(sp.kron(I, T), I) + sp.kron(sp.kron(I, I), T)).tocsr()
rhs = np.random.rand(L.shape[0])
for dt, lab in [(np.float64, 'FP64'), (np.float32, 'FP32')]:
    Lc = L.astype(dt); bc = rhs.astype(dt)
    tc = t_cpu(lambda: spla.cg(Lc, bc, maxiter=300, rtol=1e-30), 1)
    Lg = csp.csr_matrix(Lc); bg_ = cp.asarray(bc)
    tg = t_gpu(lambda: cspla.cg(Lg, bg_, maxiter=300, rtol=1e-30), 2)
    R[f'CG_Poisson_1M_{lab}_s_per_300it'] = dict(cpu_1core=round(tc, 2), gpu=round(tg, 2), speedup=round(tc/tg, 1))
print(json.dumps(R, indent=1))
json.dump(R, open('/mnt/d/wind_tall_buildings/tools/bench_cpu_gpu.json', 'w'), indent=1)
