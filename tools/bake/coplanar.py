# Finds visible z-fighting: pairs of triangles that face the same way, lie in the same plane (within 1.5 mm)
# and overlap in area. Uses the geometry exported from the page (in/pos.bin, in/tm.bin, in/scene.json).
import numpy as np, json, sys
from collections import defaultdict
P = np.fromfile('in/pos.bin', np.float32).reshape(-1, 3, 3).astype(np.float64)
TM = np.fromfile('in/tm.bin', np.int32)
mats = json.load(open('in/scene.json'))['mats']
e1 = P[:, 1] - P[:, 0]; e2 = P[:, 2] - P[:, 0]
nn = np.cross(e1, e2); ar = np.linalg.norm(nn, axis=1) * .5
n = nn / (np.linalg.norm(nn, axis=1)[:, None] + 1e-30)
c0 = P.mean(1)
# ignore faces nobody can see: undersides resting on the floor, the outside of the house
ok = (ar > 2e-6) & ~((n[:, 1] < -0.9) & (c0[:, 1] < 0.02)) & (c0[:, 0] > -0.06) & (c0[:, 0] < 14.06) & (c0[:, 2] > -0.06) & (c0[:, 2] < 9.06) & (c0[:, 1] < 2.72)
d = (n * P[:, 0]).sum(1)
# only axis-aligned-ish and any plane: quantize normal and distance
qn = np.round(n * 40).astype(np.int64)
qd = np.round(d / 0.0015).astype(np.int64)
groups = defaultdict(list)
for t in np.where(ok)[0]:
    for dd in (0, 1):  # also neighbouring distance bucket
        groups[(qn[t, 0], qn[t, 1], qn[t, 2], qd[t] + dd)].append(t)
def basis(nv):
    a = np.array([1, 0, 0]) if abs(nv[0]) < .9 else np.array([0, 1, 0])
    u = np.cross(nv, a); u /= np.linalg.norm(u); v = np.cross(nv, u); return u, v
bary = np.array([[1/3,1/3,1/3],[.6,.2,.2],[.2,.6,.2],[.2,.2,.6],[.45,.45,.1],[.1,.45,.45],[.45,.1,.45]])
def inside(p2, tri2):
    a, b, c = tri2
    def s(p, q, r): return (p[0]-r[0])*(q[1]-r[1]) - (q[0]-r[0])*(p[1]-r[1])
    d1, d2, d3 = s(p2, a, b), s(p2, b, c), s(p2, c, a)
    neg = (d1 < -1e-9) or (d2 < -1e-9) or (d3 < -1e-9); pos = (d1 > 1e-9) or (d2 > 1e-9) or (d3 > 1e-9)
    return not (neg and pos)
found = {}
for key, ts in groups.items():
    if len(ts) < 2: continue
    ts = np.array(sorted(set(ts)))
    if len(ts) > 4000: ts = ts[:4000]
    u, v = basis(n[ts[0]])
    T2 = np.stack([P[ts] @ u, P[ts] @ v], -1)  # (k,3,2)
    lo = T2.min(1); hi = T2.max(1)
    for i in range(len(ts)):
        ov = (lo[i+1:, 0] < hi[i, 0]-1e-4) & (hi[i+1:, 0] > lo[i, 0]+1e-4) & (lo[i+1:, 1] < hi[i, 1]-1e-4) & (hi[i+1:, 1] > lo[i, 1]+1e-4)
        for j in np.where(ov)[0] + i + 1:
            a, b = ts[i], ts[j]
            if abs(d[a] - d[b]) > 0.0015: continue
            if np.dot(n[a], n[b]) < 0.999: continue
            pts = bary @ T2[i]
            hit = sum(inside(p, T2[j]) for p in pts) + sum(inside(p, T2[i]) for p in bary @ T2[j])
            if hit >= 2:
                k = (min(TM[a], TM[b]), max(TM[a], TM[b]), tuple(np.round((P[a].mean(0)), 1)))
                found.setdefault(k, (a, b))
print('z-fighting candidates:', len(found))
seen = defaultdict(list)
for (ma, mb, c), (a, b) in found.items():
    seen[(mats[ma]['name'] or f'mat{ma}', mats[mb]['name'] or f'mat{mb}', ma, mb)].append(c)
for k, v in sorted(seen.items(), key=lambda x: -len(x[1])):
    print(f'{len(v):4d}  mats {k[2]}/{k[3]}  {k[0]} / {k[1]}  e.g. at', v[:4])
