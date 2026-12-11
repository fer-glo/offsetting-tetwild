"""Minimal reproduction: TetWild tracking maps output points far away from where they lie (pyramid).

Input (pyramid_input.npz): one concatenated triangle soup = 5 closed Minkowski sums (walls of a
pyramid, they overlap and intersect), 6 "thin face" triangles and a bounding box. labels[i] says
which input part triangle i belongs to. Feature edges: the boundary edges of the thin faces.

Steps:
1. tetwild with history_output, eps = 1e-6 m (eps_rel = eps / bbox diagonal)
2. Tracking(history); map the centroid of every output surface triangle to the input (to_input)
3. d_map  = distance centroid -> mapped point q
   owners_map  = input parts (labels) whose triangles contain q
   owners_geom = input parts whose triangles are within eps of the output triangle
                 (3 corners + centroid), i.e. where the output triangle actually lies
"""
import time
import numpy as np
import wildmeshing as wm

data = np.load("pyramid_input.npz")
V, F, labels = data["V"], data["F"], data["labels"]
eps_abs, eps_rel = float(data["eps_abs"]), float(data["eps_rel"])
E = data["feature_edges"]
used, local = np.unique(E, return_inverse=True)


def tri_mesh(V, F):
    return {"V": V, "vertex_attributes": {},
            "cells": {"triangle": {"connectivity": F, "attributes": {}}}}


features = {"V": V[used], "vertex_attributes": {},
            "cells": {"edge": {"connectivity": local.reshape(-1, 2), "attributes": {}}}}
options = {
    "application": "tetwild",
    "input": ["model"],
    "input_names": ["model"],
    "input_edges": ["thin_edges"],
    "eps_rel": eps_rel,
    "filter": "none",
    "skip_winding_number": True,
    "history_output": "history",
}

t0 = time.time()
out, report = wm.tetwild(options, {"model": tri_mesh(V, F), "thin_edges": features})
print(f"tetwild: {time.time() - t0:.0f} s, "
      f"{len(out['mesh']['cells']['tetrahedron']['connectivity'])} tets")

tracking = wm.Tracking(report["history"])
Vout = np.asarray(out["mesh"]["V"], dtype=float)
S = np.asarray(tracking.output_triangles, dtype=np.int64)
face, bary = tracking.to_input(S, np.full((len(S), 3), 1 / 3))
face, bary = np.asarray(face), np.asarray(bary)
warn = tracking.build_warnings
print("tracking warnings:", dict(warn))


def point_tri_dist(P, A, B, C):
    """Distance of points P (n,3) to triangles A,B,C (m,3) -> (n,m) (Ericson, closest point)."""
    P = P[:, None, :]
    ab, ac, ap = B - A, C - A, P - A
    d1, d2 = (ab * ap).sum(-1), (ac * ap).sum(-1)
    bp = P - B; d3, d4 = (ab * bp).sum(-1), (ac * bp).sum(-1)
    cp = P - C; d5, d6 = (ab * cp).sum(-1), (ac * cp).sum(-1)
    va, vb, vc = d3 * d6 - d5 * d4, d5 * d2 - d1 * d6, d1 * d4 - d3 * d2
    with np.errstate(divide="ignore", invalid="ignore"):
        denom = va + vb + vc
        v, w = vb / denom, vc / denom
        Q = A + ab * v[..., None] + ac * w[..., None]
        # vertex / edge regions
        cand = [Q]
        for X, Y in ((A, B), (B, C), (C, A)):
            XY = Y - X
            t = np.clip(((P - X) * XY).sum(-1) / (XY * XY).sum(-1), 0, 1)
            cand.append(X + XY * t[..., None])
    inside = (va >= 0) & (vb >= 0) & (vc >= 0) & (denom > 0)
    d = np.stack([np.linalg.norm(P - c, axis=-1) for c in cand])
    return np.where(inside, d[0], d[1:].min(0))


mapped = (face >= 0) & (face < len(F))
c = Vout[S].mean(axis=1)
q = np.einsum("nk,nkj->nj", bary[mapped], V[F[face[mapped]]])
d_map = np.linalg.norm(q - c[mapped], axis=1)
print(f"mapped {mapped.sum()} of {len(S)} output surface triangles")
print(f"d_map (centroid -> mapped point): median {np.median(d_map):.2e} m, "
      f"max {d_map.max():.2e} m, eps = {eps_abs:.0e} m; "
      f"> eps: {(d_map > eps_abs).sum()}")

groups = sorted(set(labels))                     # body:<id>, thin:<id>, box
A, B, C = (V[F[:, i]] for i in range(3))
tol = 1e-9 * np.linalg.norm(V.max(0) - V.min(0))
near_q = point_tri_dist(q, A, B, C) <= tol                      # input triangles containing q
pts = np.concatenate([Vout[S], c[:, None]], axis=1)             # 3 corners + centroid
dist_pt = np.stack([point_tri_dist(pts[:, k], A, B, C) for k in range(4)])  # (4, n, m)
# per part: every corner and the centroid within eps of some triangle of that part
dist_part = {g: dist_pt[:, :, labels == g].min(axis=2).max(axis=0) for g in groups}
mismatch = []
for row, s in enumerate(np.flatnonzero(mapped)):
    own_map = sorted(set(labels[near_q[row]].tolist()))
    own_geo = [str(g) for g in groups if dist_part[g][s] <= eps_abs]
    if own_map != own_geo:
        mismatch.append((s, own_geo, own_map, d_map[row]))
print(f"wrong owners via tracking: {len(mismatch)} of {mapped.sum()}")
rows = {s: r for r, s in enumerate(np.flatnonzero(mapped))}
for s, geo, mp, d in sorted(mismatch, key=lambda x: -x[3]):
    r = rows[s]
    print(f"  output triangle {s}: lies on {geo}, mapped to {mp}")
    print(f"    centroid c  = {np.array2string(c[s], precision=6)}")
    print(f"    mapped   c' = {np.array2string(q[r], precision=6)}  (|c - c'| = {d:.3e} m)")
