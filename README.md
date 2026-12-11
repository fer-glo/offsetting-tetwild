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

## Output (wildmeshing 2.0.0, Windows, one thread, about 70 s)

```
tetwild: 69 s, 42368 tets
tracking warnings: {'flat_triangle': 0, 'inverted': 0, 'merged_faces': 34, 'not_a_disk': 842, 'replaced': 0, 'total': 876, 'unlocated': 0}
mapped 5738 of 5738 output surface triangles
d_map (centroid -> mapped point): median 3.15e-04 m, max 4.01e-01 m, eps = 1e-06 m; > eps: 5576
wrong owners via tracking: 2 of 5738
  output triangle 4790: lies on ['body:f3', 'thin:f3'], mapped to ['body:f3', 'body:f4', 'thin:f3', 'thin:f4']
    centroid c  = [1.660849 1.576146 0.678302]
    mapped   c' = [1.636132 1.636132 0.727737]  (|c - c'| = 8.157e-02 m)
  output triangle 3231: lies on ['body:f3'], mapped to ['body:f3', 'body:f4']
    centroid c  = [ 1.751554  1.782579 -0.062126]
    mapped   c' = [ 1.753776  1.753776 -0.06657 ]  (|c - c'| = 2.923e-02 m)
```

The exact numbers (tets, warnings, triangle indices) differ slightly between platforms; the result is the same.

- The mapped points are up to 0.4 m away from the centroid (median 0.32 mm), with eps = 1e-6 m.
- Output triangles 4790 and 3231 lie on body f3 (4790 also on thin face f3), but c' lands on the edge where
  f3 and f4 meet (8.2 cm and 2.9 cm away), so f4 becomes an owner as well.
  In our pipeline the owners of the surface faces drive a flood fill of the tet tags, so one wrong face corrupts
  the tags of whole regions.
