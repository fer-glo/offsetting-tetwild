# TetWild tracking: mapped points far from where they lie

Minimal example for the tracking (`history_output` + `wildmeshing.Tracking`) on overlapping, non-manifold input.

## Input

`pyramid_input.npz` (same data as `pyramid_input.obj`, one group per part) is **one concatenated triangle soup**:

- `body:f1` … `body:f5`: five closed Minkowski sums (thickened walls of a pyramid). They overlap and intersect each other.
- `thin:f1` … `thin:f5`: the original thin faces (mid-surfaces of the walls), inside the bodies.
- `box`: a bounding box.

`labels[i]` is the part of triangle `F[i]`. The boundary edges of the thin faces are passed as feature curves.
Coordinates are in metres. The npz holds eps = 1e-6 m and the matching `eps_rel` (eps / bbox diagonal).

## What the script does

1. `wm.tetwild` with `history_output`, `preserve_topology` and `filter = "none"`, at `eps_rel` 1e-3 (eps 4.3 mm).
   - The mesh is one input.
   - The thin faces' boundary curves are a second input.
2. `wm.Tracking(history)`, then `to_input` for the centroid c of every output surface triangle → mapped point c'.
3. Compares two things:
   - where the output triangle actually lies: the input parts within eps of its 3 corners and its centroid;
   - where the tracking puts it: the part of the input triangle `to_input` returns.

   It also prints the owners a flood fill should use: that part, plus the parts with a coplanar triangle containing c'. That covers coincident parts such as thin f1 on body f1. Earlier versions took every part with a triangle containing c'. That names both parts whenever c' lands on a crease, even when the point is mapped correctly.

Options:

- `--eps-rel X` or `--eps-abs X` sets eps. `--eps-abs 1e-6` is the original example's.
- `--no-preserve-topology` lets tetwild change the topology of the tracked surface.

## Run

The fixes for this example are in [wildmeshing-toolkit#1244](https://github.com/wildmeshing/wildmeshing-toolkit/pull/1244). They are not in a release yet: until it is merged, install from its branch; after that, from main. Building takes a while: it is a C++ build.

```
pip install numpy "wildmeshing @ git+https://github.com/wildmeshing/wildmeshing-toolkit@tracking-pyramid-fixes"
python repro_tracking.py                              # eps_rel 1e-3, topology preserved
python repro_tracking.py --eps-rel 1e-4
python repro_tracking.py --eps-abs 1e-6                # the original eps, about 4 min
```

The script uses main's API: the feature curves are an entry of `input` (2.0.0's `input_edges` is gone), and `eps_simplify` is set to eps / 2, which is what 2.0.0 used. It does not run with wildmeshing 2.0.0 from PyPI.

## Output (wildmeshing-toolkit#1244 at `3d8c77b3fb`, macOS arm64, one thread)

```
eps = 4.261e-03 m (eps_rel 1.0e-03), preserve_topology = True
tetwild: 65 s, 49349 tets
tracking warnings: {'flat_triangle': 0, 'inverted': 0, 'merged_faces': 0, 'not_a_disk': 0, 'replaced': 0, 'total': 0, 'unlocated': 0}
mapped 7014 of 7014 output surface triangles
d_map (centroid -> mapped point): median 7.89e-04 m, max 6.61e-02 m, eps = 4.3e-03 m; > eps: 422
mapped onto a part the triangle does not lie on: 0 of 7014
```

| eps | topology preserved | tetwild | tracking warnings | max d_map | mapped onto a part it does not lie on |
|---|---|---|---|---|---|
| eps_rel 1e-3 (4.3 mm) | yes | 65 s | 0 | 6.6 cm | 0 of 7014 |
| eps_rel 1e-3 | no | 34 s | 161 | 7.5 cm | 4 of 4964 |
| eps_rel 1e-4 (0.43 mm) | yes | 88 s | 0 | 8.3 cm | 5 of 9358 |
| eps_rel 1e-4 | no | 36 s | 94 | 7.3 cm | 0 of 4982 |
| 1e-6 m | yes | 258 s | 0 | 9.6 cm | 0 of 13396 |
| 1e-6 m | no | 35 s | 48 | 5.3 cm | 0 of 5132 |

Before the fixes (wildmeshing-toolkit main at `ea3953793d`), the same runs mapped points 0.42 m to 1.03 m away, with 593 to 784 warnings. At eps_rel 1e-4 with topology preserved, 294 triangles were mapped onto a part they do not lie on.

- **d_map is not bounded by eps.** eps bounds how far the output surface is from the input, not how far along the surface the map moves a point. A few centimetres on triangles about 30 cm across is the map's ordinary drift.
- **With topology preserved at 1e-4**, the 5 triangles mapped onto the wrong part are small triangles on the crease between body f4 and body f5. Each is mapped less than 0.3 mm from its centroid, closer than eps, onto the other side of the crease.
- **Without topology preservation at 1e-3**, 4 triangles of body f4 are mapped 3.6 cm onto body f5. The warnings left without topology preservation come from the topology changes themselves: welds of coincident vertices, and collapses that merge faces. Keep `preserve_topology` on when the owners drive a flood fill.
- **At 1e-6 m with topology preserved**, tetwild needs to refine down to edges near eps. Insertion leaves vertices about 1e-16 m apart where four walls meet, and with topology preserved it may not merge them. The script sets `stuck_refine_min_scalar` so refinement can go that far; without it tetwild does not finish. [wildmeshing-toolkit#1245](https://github.com/wildmeshing/wildmeshing-toolkit/pull/1245) makes that the default.

The runs shared the machine, so the times are rough. Triangle counts and indices differ between platforms.
