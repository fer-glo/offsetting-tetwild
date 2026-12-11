"""Minimal reproduction: TetWild tracking maps output points far away from where they lie (pyramid).

Input (pyramid_input.npz): one concatenated triangle soup = 5 closed Minkowski sums (walls of a
pyramid, they overlap and intersect), 6 "thin face" triangles and a bounding box. labels[i] says
which input part triangle i belongs to. Feature curves: the boundary edges of the thin faces.

Steps:
1. tetwild with history_output and preserve_topology, eps_rel = 1e-3 (--eps-rel, --eps-abs and
   --no-preserve-topology change them)
2. Tracking(history); map the centroid of every output surface triangle to the input (to_input)
3. d_map  = distance centroid -> mapped point q
   owners_map  = the part of the input triangle to_input returns, and the parts coincident with
                 it at q (a coplanar triangle of another part that contains q)
   owners_geom = input parts whose triangles are within eps of the output triangle
                 (3 corners + centroid), i.e. where the output triangle actually lies
   A face is mapped wrong if the part of its returned triangle is not one it lies on.

Needs wildmeshing built from the toolkit's main branch (see README.md): the API below is main's,
and the tracking fixes are not in a release yet.
"""
import argparse
import time
import numpy as np
import wildmeshing as wm

data = np.load("pyramid_input.npz")
V, F, labels = data["V"], data["F"], data["labels"]
E = data["feature_edges"]
used, local = np.unique(E, return_inverse=True)
# The npz holds eps = 1e-6 m and the matching eps_rel; their ratio is the bbox diagonal.
diag = float(data["eps_abs"]) / float(data["eps_rel"])

ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
g = ap.add_mutually_exclusive_group()
g.add_argument("--eps-rel", type=float, default=1e-3, help="eps relative to the bbox diagonal")
g.add_argument("--eps-abs", type=float, help="eps in metres (the original example used 1e-6)")
ap.add_argument("--no-preserve-topology", dest="preserve_topology", action="store_false",
                help="let tetwild change the topology of the tracked surface")
args = ap.parse_args()
eps_rel = args.eps_abs / diag if args.eps_abs is not None else args.eps_rel
eps_abs = eps_rel * diag


def tri_mesh(V, F):
    return {"V": V, "vertex_attributes": {},
            "cells": {"triangle": {"connectivity": F, "attributes": {}}}}


features = {"V": V[used], "vertex_attributes": {},
            "cells": {"edge": {"connectivity": local.reshape(-1, 2), "attributes": {}}}}
options = {
    "application": "tetwild",
    # The feature curves are an input of their own (wildmeshing 2.0.0 took them as input_edges).
    "input": ["model", "thin_edges"],
    "input_names": ["model", "thin_edges"],
    "eps_rel": eps_rel,
    # The simplification's envelope no longer follows eps and may not exceed it; 2.0.0 used half.
    "eps_simplify": eps_abs / 2,
    "preserve_topology": args.preserve_topology,
    "filter": "none",
    "skip_winding_number": True,
    "history_output": "history",
    # Let stuck-element refinement ask for edges as short as eps. Without this its floor is 1e-3
    # of the target length (0.05 of the bbox diagonal), 2.1e-4 m here. Below eps_rel 5e-5 with
    # topology preserved, the run then stalls around vertices closer together than that, which
    # it may not merge. wildmeshing-toolkit#1245 makes this the default.
    "stuck_refine_min_scalar": min(1e-3, eps_abs / (0.05 * diag)),
}
print(f"eps = {eps_abs:.3e} m (eps_rel {eps_rel:.1e}), "
      f"preserve_topology = {args.preserve_topology}")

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
      f"max {d_map.max():.2e} m, eps = {eps_abs:.1e} m; "
      f"> eps: {(d_map > eps_abs).sum()}")

groups = sorted(set(labels))                     # body:<id>, thin:<id>, box
A, B, C = (V[F[:, i]] for i in range(3))
normal = np.cross(B - A, C - A)
normal /= np.linalg.norm(normal, axis=1, keepdims=True)
tol = 1e-9 * np.linalg.norm(V.max(0) - V.min(0))
near_q = point_tri_dist(q, A, B, C) <= tol                      # input triangles containing q
pts = np.concatenate([Vout[S], c[:, None]], axis=1)             # 3 corners + centroid
dist_pt = np.stack([point_tri_dist(pts[:, k], A, B, C) for k in range(4)])  # (4, n, m)
# per part: every corner and the centroid within eps of some triangle of that part
dist_part = {g: dist_pt[:, :, labels == g].min(axis=2).max(axis=0) for g in groups}
mismatch = []
for row, s in enumerate(np.flatnonzero(mapped)):
    f = face[s]
    # The part of the returned triangle, and every part with a triangle containing q in the same
    # plane: where parts coincide (thin f1 on body f1) q names one triangle of one of them. Not
    # every part with a triangle containing q: on a crease q lies on triangles of both parts.
    coplanar = near_q[row] & (np.abs(normal @ normal[f]) > 1 - 1e-9)
    own_map = sorted({str(labels[f])} | set(labels[coplanar].tolist()))
    own_geo = [str(g) for g in groups if dist_part[g][s] <= eps_abs]
    if str(labels[f]) not in own_geo:
        mismatch.append((s, own_geo, own_map, d_map[row]))
print(f"mapped onto a part the triangle does not lie on: {len(mismatch)} of {mapped.sum()}")
rows = {s: r for r, s in enumerate(np.flatnonzero(mapped))}
for s, geo, mp, d in sorted(mismatch, key=lambda x: -x[3]):
    r = rows[s]
    print(f"  output triangle {s}: lies on {geo}, mapped to {mp}")
    print(f"    centroid c  = {np.array2string(c[s], precision=6)}")
    print(f"    mapped   c' = {np.array2string(q[r], precision=6)}  (|c - c'| = {d:.3e} m)")
