# TetWild tracking: mapped points far from where they lie

Minimal example for the tracking (`history_output` + `wildmeshing.Tracking`) on overlapping, non-manifold input.

## Input

`pyramid_input.npz` (same data as `pyramid_input.obj`, one group per part) is **one concatenated triangle soup**:

- `body:f1` … `body:f5`: five closed Minkowski sums (thickened walls of a pyramid). They overlap and intersect each other.
- `thin:f1` … `thin:f5`: the original thin faces (mid-surfaces of the walls), inside the bodies.
- `box`: a bounding box.

`labels[i]` is the part of triangle `F[i]`. The boundary edges of the thin faces are passed as feature edges.
Coordinates are in metres, eps = 1e-6 m (`eps_rel` = eps / bbox diagonal).

## What the script does

1. `wm.tetwild` with `history_output`, one input mesh, `filter = "none"`.
2. `wm.Tracking(history)`, then `to_input` for the centroid c of every output surface triangle → mapped point c'.
3. Compares
   - where the output triangle actually lies: input parts within eps of its 3 corners and its centroid, with
   - where the tracking puts it: input parts whose triangles contain c'.

## Run

```
pip install wildmeshing==2.0.0 numpy
python repro_tracking.py
```

## Output (wildmeshing 2.0.0, Python 3.10, Linux, one thread, about 80 s)

```
tetwild: 82 s, 42294 tets
tracking warnings: {'flat_triangle': 0, 'inverted': 0, 'merged_faces': 34, 'not_a_disk': 840, 'replaced': 0, 'total': 874, 'unlocated': 0}
mapped 5746 of 5746 output surface triangles
d_map (centroid -> mapped point): median 3.18e-04 m, max 4.01e-01 m, eps = 1e-06 m; > eps: 5580
wrong owners via tracking: 1 of 5746
  output triangle 3170: lies on ['body:f3'], mapped to ['body:f3', 'body:f4']
    centroid c  = [ 1.751554  1.782579 -0.062126]
    mapped   c' = [ 1.753776  1.753776 -0.06657 ]  (|c - c'| = 2.923e-02 m)
```

- The mapped points are up to 0.4 m away from the centroid (median 0.32 mm), with eps = 1e-6 m.
- Output triangle 3170 lies only on body f3, but c' lands on the edge where bodies f3 and f4 meet (2.9 cm away).
  In our pipeline the owners of the surface faces drive a flood fill of the tet tags, so one wrong face corrupts
  the tags of whole regions.
