# Development guide

[Usage](README.md) · [Change history](CHANGELOG.md)

The generator uses the Python standard library.

## Code and entry points

| Module in `src/gen_xylemical_svg/` | Responsibility |
| --- | --- |
| `cli.py` | Parse arguments, choose seeds, and create files exclusively. |
| `layout.py` | Place circles, select snap points, correct turns, and fit bumps and cutouts. |
| `nested_grid.py` | Subdivide seeded blocks and construct their local lattices. |
| `geometry.py` | Compute tangents and arcs, check intersections, and validate closed contours. |
| `render_svg.py` | Serialize the background, contours, guides, bounds, and metadata. |

At the project root, `xylemical-svg` links to the launcher and `gen_xylemical_svg` links to the source package. Without symlink support, run `python3 gen-xylemical-svg` from the root or `python3 -m gen_xylemical_svg` from `src/`. Both commands print help without arguments.

All numeric CLI arguments reject a trailing percent sign. The CLI divides `--cross-prob`, `--slot-prob`, and `--bump-prob` by 100 before calling `generate`. The Python API accepts probabilities from 0 to 1. Density stays in percentage units.

```python
from gen_xylemical_svg.layout import Grid, generate
from gen_xylemical_svg.render_svg import render_svg

layout = generate(Grid(), density=15, prob=0.62, seed=15, rotation_direction="ccw",
                  slot_prob=0.38, bump_prob=1.0)
svg = render_svg(layout, 15, guides=True)
```

## Grid and radius series

Both grid dimensions must be at least 2. With positive neighbor spacing G, a square grid places points at (iG, jG). The regular triangular grid (`triangle`) has horizontal pitch √3G/2 and vertical pitch G. Odd columns shift down by G/2.

In `nest` mode, `generate` binds the seed to a copy of the grid. A separate random stream selects n from 3, 2, and 1 for each parent block. Adjacent sites within a parent have pitch 3G/n.

For each square grid dimension, `_bands` divides the length into q full bands of width three and a remainder of zero, one, or two. If present, the remainder occupies one of the q + 1 boundaries with equal probability. The row and column draws use independent seed streams so the full blocks retain their row-major subdivision sequence.

`_square_nest` groups the sites of partial blocks by their position relative to the band intersection. Each nonempty arm contributes one sampling block across its full width and length. The intersection contributes one block containing one, two, or four sites. Without a crossing, a single band contributes one block. Grouping keeps the original site coordinates and local axes.

`_interior_sites` removes the fifth site from each complete 3×3 square. Remainder bands keep all their sites. The center still contributes local axes to the lattice.

For triangular nests, `_parents` places the midpoint of a shared horizontal base at the center of the frame. Each equilateral triangle has side 4G and height 2√3G. Adjacent triangles alternate orientation every 2G across a row. The frame retains the regular grid dimensions of (cols − 1)√3G/2 by (rows − 0.5)G.

Measure a and b from the apex along unit vectors pointing to the two base corners. In units of G, set `s = 3/n` and `t = (4 − (n − 1)s)/3`. Place sites at `(a, b) = (t + is, t + js)` for nonnegative integers i and j with i + j < n. This centers 6, 3, or 1 sites on the parent centroid. At the finest spacing, the outer sites lie G/√3 from each adjacent side. Sites across a shared edge are therefore at least 2G/√3 apart.

Clip sites to the frame. Each retained site has axes of constant a, b, and a + b, clipped to both the parent and the frame. Stage one groups triangles that meet a frame edge along a positive length. A triangle meeting two adjacent edges belongs exclusively to their corner. For opposite edges use the one nearer the centroid. Vertical ties favor the top. Horizontal ties favor the left for upward triangles and the right for downward triangles. Each interior triangle forms its own block. Ignore empty groups. If fewer than two blocks remain, retry with n = 3 throughout.

`layout.grid.nest` holds the sites and local axes. Each axis ends at its block boundary or the outer grid extent. Stage two uses these clipped axes for grid crossings unless `--axial-tangents` is active. The original grid extent determines the radius target in both modes.

The base radius equals G times the coefficient below times the positive `--r-scale`.

| `--r-type` | Square | Triangular (`triangle`) |
| --- | --- | --- |
| `grid-perfect` | 1/(2√2) | √3/6 |
| `area-equivalence` | 0.3536 | 0.2625 |

The six entries in `--r-ratio-array` are strictly increasing integers from 0 to 11. The generator preserves their order in the input and SVG metadata. All seven series support `--r-mapping`.

Each series fits its largest radius to `--r-max-percent` of the shorter grid span, preferring the smaller radius in a tie. The six non-chromatic series add the same integer shift k ≥ 0 to each input index. The shifted indices can exceed 11. In the primary series, the shift selects prime indices before the generator subtracts 2 from each prime.

Measure the span as the smaller of (columns − 1) × horizontal pitch and (rows − 1) × G. Turn corrections and slot bends move down one selected level, skipping omitted terms.

The CLI uses `argparse.SUPPRESS` for `--chromatic-cycle-ratio` to reject explicit values for other series, including the default value.

Let n be the zero-based series index and p the corresponding prime in 2, 3, 5, 7, 11, …. For `chromatic`, C is the finite multiplier from `--chromatic-cycle-ratio`, greater than 1 and defaulting to 4 on every grid.

| Series | Multiplier |
| --- | --- |
| `chromatic` | `C ** (n / 12)` |
| `golden` | `1.272 ** (n / 2)` |
| `supergolden` | `1.2106 ** (n / 2)` |
| `primary-golden` | `1.272 ** ((p - 2) / 12)` |
| `primary-supergolden` | `1.2106 ** ((p - 2) / 12)` |
| `natural` | `n + 1` |
| `prime` | `p` |

For `chromatic`, choose a peak index P at least as large as the highest pitch. Compare the two steps around the logarithm of the target in linear units. This avoids scanning a long series when C is close to 1. The largest multiplier is `C ** (P / 12)` in both modes.

The default `direct` mapping uses the six selected multipliers unchanged. For `inverse`, each multiplier x becomes `min × max / x`, where min and max are the endpoints after grid fitting. This reflects the values about their geometric mean on a logarithmic scale. Placement uses the result in ascending order. Earlier bridge terms below the minimum stay unchanged.

For the geometric progressions `chromatic`, `golden`, and `supergolden`, reflecting an index n to `first + last − n` gives the same reciprocal mapping while keeping the exponent integral in series steps. The other four series use the selected values directly in the reciprocal formula. In particular, reflecting prime indices would give different results. The implementation preserves both endpoints exactly.

For powers of two, split the exponent into whole octaves and a remainder. Applying the octave factor with `ldexp` keeps doublings exact, including every six steps for C = 4. The bridge series uses the same multiplier to preserve strict diameter comparisons.

The four golden and primary series retain the arithmetic mean spacing of the six cyclic gaps, which sum to 12 and average 2. In each primary series, p = 2 gives a multiplier of 1 and a prime gap of 6 gives the same ratio as one ordinary index step.

If the largest unshifted radius already exceeds the target, the shift stays at zero. All seven series use the grid’s base radius, including `--r-scale`, for both the selected terms and earlier bridge terms in `diameter` mode. The CLI also accepts `--ratio-type` and `--max-r-percent` as aliases for `--r-ratio-type` and `--r-max-percent`.

Density must be greater than 0 and at most 100. The contour budget is `floor(site_count × density / 100 + 0.5)`. A regular 13×13 grid gives 25 sites at the CLI default of 15% and 4 at 2.5%. Regular grids reject budgets below two. Nested grids count sites after subdivision and raise the budget to two if needed. Later snaps, bumps, alignment circles, and slots use this budget even when the block count limits stage one. Turn corrections can exceed the budget.

## Stage 1 — Construct the convex outline

In `nest` mode, sample `min(budget, block_count)` nonempty blocks uniformly without replacement from `layout.grid.nest.blocks`. Choose one site uniformly from each selected block. By default all fitting attempts and the two-circle fallback use this same sample. The restriction applies to the original snap anchors, including edge snaps.

Sample grid indices without replacement across all rows and columns, then convert them to lattice coordinates. Start each fitting attempt with the same sites. Reversing their order for counterclockwise traversal changes which sites receive each random radius and snap direction. Each candidate draws its radius uniformly from levels 2 through 6. The same five levels apply to the fallback and to any later resizing of these circles. New notch and slot circles can use level 1.

Start at the rightmost point of the candidate disks. Rotate the outward normal in the selected direction to find successive supporting tangents. For disks A and B, a common external tangent has unit normal n satisfying `n · (B.center − A.center) = A.radius − B.radius`. At a shared support, choose the farthest contact along the tangent. This skips circles with no exposed arc. Only retained circles supply center lines for stage two and appear in the guides.

With horizontal pairing disabled, retry radii and snap directions on the same sites when the outline fails the geometry checks or lacks an adjacent equal-radius pair. After 32 unsuccessful attempts, use the first sampled site in traversal order and the sampled site farthest from it. This two-circle fallback also handles a sample of exactly two sites. Both circles share a radius drawn from the five larger levels.

The `--snap-type` option selects the point on each initial circle that coincides with a grid point. The axis runs from the center to the extremum in SVG coordinates on both grids.

| Mode | Eligible points on a circle with center (x, y) and radius r |
| --- | --- |
| `center` (default) | (x, y) |
| `edge` | A mix of horizontal and vertical extrema |
| `horizontal-edge` | Left or right, (x ± r, y) |
| `vertical-edge` | Top or bottom, (x, y ± r) |

In `edge` mode each candidate draws from all four extrema. An accepted contour with at least four initial circles must use all four directions. Three circles use distinct directions. The two-circle fallback uses one of each axis. Directional modes draw from the two extrema on the chosen axis. Later arcs can touch center lines at any angle.

All initial circles turn in the same direction and use external tangents. Reversing traversal can change the assigned radii, subsequent pair selections, and final contacts. A two-circle outline can retain the same shape in either direction.

### Optional horizontal pairs

`--horizontal-pair` accepts `top`, `bottom`, `both`, or `either`. In SVG coordinates, use sign s = −1 for the top and +1 for the bottom. The circle maximizing `s × cy + r` supplies the radius and anchor row. Each pair occupies two distinct sampling blocks.

The minimum horizontal center distance is `(cols − 1) × pitch × pair_min_percent / 100`. Use G for the square pitch and √3G/2 for the triangular pitch. The frame width excludes margins and stays fixed across nested subdivisions. The default is 38%. Zero disables the minimum. A value of 100 requires a center span at least as wide as the frame.

Prefer a second sampled site on the support row. Opposing left and right snaps increase the horizontal distance between centers by 2r relative to the anchors. Keep the original seeded partner if it qualifies. Otherwise try another partner, another first site on that row, then nearby rows. When moving a pair inward from a sparse boundary, try the largest foundation radius for the pair and reduce or relocate any circle that still projects beyond the support.

Recompute the convex contour and verify that both endpoints of an exposed tangent reach the requested support. Its adjacent circles must share a radius and center height. Recheck the minimum center distance on the exposed circle centers, allowing for floating-point roundoff at the threshold. The closing edge is eligible. The `both` mode requires four distinct exposed circles. Mixed `edge` snapping still requires all four extrema on contours with at least four circles, which can prevent a fit on small samples.

Try up to 64 placements, or 256 for mixed `edge` snapping to accommodate its extra direction constraints. After every 32 misses, `either` switches sides and `both` reverses the fitting order. Report a fit error if the request remains unsatisfied. Store the requested directed line segments in `Layout.paired_tangents` after a successful fit. For `either`, store only the side that succeeded, even if the opposite side also has a horizontal tangent.

Stage two excludes these segments from the edges that a notch can replace. Protection leaves the eligible center lines unchanged. Segment endpoints identify the protected tangents even when insertions shift indices or the closing edge is involved. Reject turn corrections that would alter a protected tangent. Stage three can still open a slot on that edge.

## Stage 2 — Snap concave arcs to center lines

### Select center lines

For n circles retained on the stage-one contour, the center line mode determines the eligible pairs.

- `all` uses all n(n−1)/2 unordered pairs, including nonadjacent circles.
- `radial` first draws one index uniformly from the n circles using the seeded random stream. That circle is the origin of all n−1 candidate lines. Each other circle supplies one endpoint.
- `radial-max` (default) samples all n(n−1)/2 pairs, then groups the sampled lines by each possible origin. Each pair contributes to both endpoints. Within a group, orient each line from the shared origin and preserve the shuffled pair order.

Draw once per eligible line with probability `--cross-prob` (default 62%) and shuffle the selected lines before fitting. At 100% all eligible lines enter the candidate list. At 0% the convex outline remains intact. Geometry checks and the circle budget can reduce the accepted count to zero. A bump or slot requires at least one accepted snap. The slot axis is independent of the radial origin.

In `radial-max`, fit each nonempty group on the original stage-one contour with the same budget. Keep the existing trial order for seed continuity, with larger candidate groups first and seeded ordering within ties. Score each completed trial by the number of accepted stage-two snaps after turn corrections. Even at 100% probability, the geometry can give different scores to origins with equally many candidates.

Retain every layout tied for the highest positive score. Choose uniformly among ties with the seeded random stream and reuse the winning layout. If no snaps fit, keep the original contour. The maximum covers one fitting run per eligible origin. Each run uses the usual placement order and replay rules. Bumps, alignment circles and slots are added only after selection.

### Place C at a grid crossing by default

The sampled reference centers P and Q define an open segment. A and B are the immediate contour neighbors of the proposed circle C. The two pairs can differ. Consider every available outer edge A–B except the protected horizontal tangents.

Intersect the open segment PQ with every grid line. Exclude the endpoints, merge coincident hits, and skip parallel or coincident lines. A pair without a crossing yields no notch. Shuffle the eligible edges and try those closest to parallel with PQ first.

For each edge, draw a fraction between 0.28 and 0.72 and also try 0.5, 0.25, and 0.75. Measure from Q for counterclockwise traversal. Select the nearest crossing to each fraction and try repeated hits only once. Sample one eligible radius per crossing. Offset C from the crossing along the normal to PQ, then verify contact visibility, winding, intersections, and clearance. This mode never inserts an alignment circle D.

### Rank the tangents with `--axial-tangents`

Set `Grid(axial_tangents=True)` in Python. Both modes use the same radius eligibility and normal direction. Only this mode searches for axial solutions and ranks them.

1. Require `rC < rB`. From the six radius levels, try every smaller radius between 28% and 85% of the current mean. If none qualify, try the smallest level provided B is larger.
2. Let Δ = Q − P. Choose the unit normal N so that the concave arc at the contact follows the direction of travel along A–B. Write the contact as `P + tΔ` and the center of C as `P + tΔ + rC N`, where 0 < t < 1.
3. For each neighbor K in {A, B}, solve `C.y = K.y ± (rK + rC)` for horizontal internal tangents and `C.x = K.x ± (rK + rC)` for vertical ones. Skip division along a constant coordinate. Also probe the quarter, half, and three-quarter points to cover coincident constraints and supply diagonal alternatives. No grid intersections enter the search.
4. Reconstruct both directed internal tangents. Require separate circles and a visible contact strictly inside the new arc. The equations give possible positions for either tangent branch, so the actual direction must be measured after construction.
5. For a unit tangent u, set `p = min(ux², uy²)`. Its binary entropy in bits is `H = −p log₂ p − (1 − p) log₂(1 − p)`. A horizontal or vertical line has H = 0, with a tolerance of 10⁻¹⁰ on the smaller direction component. A 45° line has H = 1.
6. For each sampled segment, sort candidates by the lower of the two entropies, then by the higher. The seed breaks ties. This favors an exact axial tangent and then a second tangent near an axis. The search minimizes over the candidates for one segment at a time. It makes no global optimality claim for the full outline or the continuous set of diagonal positions.
7. In order of increasing score, check winding, intersections, clearance, earlier contacts, and the successor radius constraint. Keep the first valid placement. Subsequent corrections, bumps, and open slots must preserve at least one axial tangent at every snap accepted with that property.

### Correct half-turns

Read A → C → B from the contour before any return corrections, wrapping at the closing edge. B is the circle immediately after C, even when the center line used to snap C comes from a different pair. Traverse the original indices in reverse so insertions leave the remaining indices valid. A convex sweep of at least 180° with A’s center inside the contour triggers an attempt to insert E between A and C.

Start with A’s current radius for both A and E. Their common external tangent runs parallel to AE. Let u be the incoming unit tangent at A. The mode fixes the center distance before the first attempt. Skip zero distances.

- `tangent` (default) sets `AE = 0.38 × |B − A|` and places E at `A − AE × u`.
- `center-line` sets `AE = 0.38 × |C − A|`. Measure the directed angle from u to C − A in the outer turn direction. Up to and including 180°, place E at `A + 0.38 × (C − A)`. Above 180°, place E at `A − AE × u` for an exact half-turn. Reevaluate the angle after each radius change.

Both modes use the same validity checks.

- Rebuild the contour. Require a turn of at most 180° at A and a nonzero arc shorter than 180° at E. Check visible contacts, protected tangents, intersections and both clearance contours. Later insertions must preserve exact half-turns and keep smaller turns within the limit.
- On failure, reduce A and E together by one selected level. Keep the center of A and the length AE fixed. Recompute u and the center of E for each radius. Stop at level 2, the smallest permitted foundation radius. The guides retain the original circle and anchor when shrinking changes an edge snap.
- If all sizes fail, retry with half the clearance for the auxiliary parallel contours. The actual contour still has to pass every geometry check. If necessary, replay the selected pairs and keep only correctable insertions.

During replay, a snap on an unprotected edge may still require a return that changes a protected tangent. Diagnose this case by fitting the return on a temporary copy without the protection. Discard that copy. If the return fits there, resume the ranked search for that center line with all protection and geometry checks enabled. Restore the random state after the additional trials. If no placement fits, advance to the next sampled pair without repeating the probability draw.

After correction and again after adding a bump, check the whole loop. An interior-centered convex arc may sweep at most 180°. During these stages, an exact half-turn requires the following circle to have the same radius and turn direction.

The following `tangent` example tries radius multipliers 13, 11 and 7 in order. The third attempt fits. AB measures about 171.71 units and AE stays at 65.25 units on every attempt.

```sh
python3 gen-xylemical-svg --seed 22 --grid-type triangle --grid-size 17x17 --density 38.2 \
  --r-ratio-type prime --r-ratio-array "0 1 2 3 4 5" --r-max-percent 25 \
  --center-line-mode all --cross-prob 24 --rotation-direction cw --axial-tangents --guides
```

### Fit a bump to a stage-two snap

Select an existing concave circle C snapped to the center line PQ. Keep its radius, center, and original snap point. Here A is the foundation circle just before the bump. Insert a shoulder and tip D between A and C. Form all ascending pairs of selected radii above the radius of C. Try them in seeded random order, assigning the smaller value to D and the larger to the shoulder. Skip C if fewer than two larger levels exist. Skip placements that would split a half-turn correction.

The tangent at the snap point on C supplies the directed axis parallel to PQ. Draw the approach from A along that axis and place the shoulder center one shoulder radius outward from the line. Let S be the sum of the shoulder and tip radii. For bump height H, move from the shoulder center by `x = √(H(2S − H))` along the axis and S − H inward to locate D.

For approach length L, the displacement from A to D has components L + x along the axis and rD − H − rA across it. External contact requires a center distance of rA + rD. The minimum approach is therefore `max(G/2, √((2rD − H)(2rA + H)) − x)`. Round the contact bound outward by a few units of floating-point precision. Clamp a shorter draw to this bound and reject fits outside the available interval. Recheck the center distance before accepting the candidate. The constraint applies only to D and the preceding foundation circle A.

The shoulder and D turn in opposite directions and share a single external contact. Emit adjacent arc commands at that point and use an internal tangent from D to C. Check all earlier snap points and both clearance contours. Subsequent open slots preserve the approach, the shoulder contact, and the D–C tangent.

The first pass samples one height and approach length per radius pair. If every placement fails, a second pass tries all three heights (38%, 62%, and 85% of D’s radius) without another probability draw. For each height, the perpendicular separation of D and C is fixed. Resolve the required center distance along the approach axis to bound the length of the incoming tangent. Check the shortest permitted length, the midpoint, and a position at or near the far limit. Each candidate still passes the same contact, clearance, and return checks.

### Align the second tangent with `--axial-tangents`

After fitting the optional bump, inspect the two tangents at each concave circle C. When exactly one has zero direction entropy, try to replace the diagonal link with two links. For a diagonal A–C, insert D with the radius and turn of A. D–C is an internal tangent and A–D is an external tangent that can remain diagonal. For a diagonal C–B, mirror the construction and use B’s radius. Keep C and its center-line contact fixed. This D is separate from the tip of a bump.

For each cardinal unit tangent u in traversal order, let N be its perpendicular multiplied by the outer turn sign. The center of D is `C + (rC + rD)N + sLu`, where L is the positive internal tangent length and s is −1 for D–C or +1 for C–D. Let Δ point from C to the original neighbor. Require `Δ·N > rC + rD` for an outward turn below 180° at D. Bound L by `s(Δ·u)` to keep D between the centers along the tangent.

Try the upper bound first. It makes the tangent between equal circles perpendicular to the cross tangent, giving a 90° turn at D. Keep the grid anchor if that position also fits the stage-one snap rule. Otherwise, if the right angle fails validation, try unused grid anchors in descending order of L. In nested mode skip blocks already used by retained grid circles or earlier alignment anchors. Finally try the original center segment and 75%, 50%, and 25% of the bound.

Rebuild the loop and check both tangents at C, every visible contact, turn limits, intersections, and clearance. Skip placements that would split a turn correction or a bump. An accepted D costs one circle and no random draws. Open slots preserve both links at C and the equal-radius pair at D. A failed search leaves the original shape intact.

### Feature probabilities

After at least one successful snap, the generator always tries a bump at the default `--bump-prob 100` if the budget has room for two more circles. After notch alignment it checks the remaining budget and tries a slot with probability 38%. Closed slots need two circles and open slots need three. Each feature gets at most one probability draw per glyph. Both draws use the seeded random stream, so a bump attempt can affect the subsequent slot draw and available space.

## Stage 3 — Fit a slot

The default `closed` mode fits a separate inner contour. In `open` mode the channel becomes part of the outer contour. In `random` mode the seeded generator shuffles the two types and accepts the first one that fits. A failed placement leaves the existing outline intact.

Both types use a reference tangent of length L. Skip pairs already used for a snap and check parallel snap lines for conflicts. Choose either endpoint of the edge and a radius r from either adjacent circle. In `tip` and `corner` modes, move inward by r along the normal to obtain target P. Let h be the radius of the semicircular end.

| `--slot-snap-type` | Point aligned with P | Distance from outer tangent to slot axis |
| --- | --- | --- |
| `tip` | Longitudinal tip of the near semicircle | r |
| `corner` | Near corner of the oriented bounding rectangle | r + h |
| `diameter` (default) | Longitudinal tip at the sampled depth | 2b + h |

In `tip` and `diameter` modes the tip coincides with P. In `corner` mode the extended side meets the perpendicular through the tip at P. In all modes the semicircle center lies h from the tip along the slot axis.

Only the bridge radius can fall outside the six levels. For `diameter`, include all smaller terms of the original series. Find the largest radius b in the series with 2b < h. Shuffle that entry and its immediate neighbors with the seeded generator. Omit missing neighbors and skip this cap if no base entry qualifies. The upper neighbor may have a diameter equal to or greater than h. For each selected radius, try a tip depth of 2b + h. Apply the usual clearance and intersection checks. An open slot uses the selected radius directly for the bridge. A closed slot uses the same depth without adding a circle to the path. The selected outer radius r still sets the bend size for open slots.

### Closed slot

Place the second circle at a distance of 0.38L or 0.24L along the axis. Join the two equal circles with parallel tangents. Both tips must project within the reference tangent. The entire slot, including a clearance margin, must fit inside the outer contour.

### Open slot

The second center of the equivalent closed slot defines the elbow E. Take E as the origin, with x pointing along the slot from the cap toward E and y pointing inward from the reference tangent.

The outgoing wall must pass at distance h from E and touch the original circle at the far end of the reference edge. Solve this directed tangent using a construction circle of radius h at E. Only the resulting line enters the construction. The target circle keeps its center, radius, and turn direction. When starting from the opposite endpoint, reverse the tangent calculation and both turn signs.

Let θ be the turn from the slot axis toward the opening. The interior angle is π − θ. Set k = tan(θ/2). A single semicircle of radius b = d/2 spans the gap d between the near wall and the reference tangent. Place its center at −(h + b)(k, 1). This keeps the outgoing axis h + b from the center, preserving the channel width of 2h at the turn. This circle alone can use an off-series radius and make a convex half-turn without an equal-radius successor.

Use the entry immediately preceding r in the selected radius series for the bend radius R. The selected outer circle (`cutoutRadiusSource`) and the tangent destination (`slotTarget`) can differ. Skip the candidate if r has no predecessor or if R fails to exceed both b and h within the relative tolerance. Place the bend center at (h − R)(k, 1) so the arc touches the far slot wall and the outgoing tangent. The tangent runs directly from the bend to the target.

Insert the bridge, rounded cap, and bend in order from the snapped side of the edge. Reverse the order when the snap starts at the other endpoint. Reject candidates with no valid tangent or insufficient wall length. Rebuild the full loop and check snap visibility, half-turns, clearance, and nonadjacent intersections.

## Geometry and SVG output

In SVG coordinates, y increases downward. Signed radii use positive turns for clockwise arcs and negative turns for counterclockwise arcs. Overlapping or touching circles allow only external straight tangents. At a bump, E and D share an arc endpoint instead. Use `Layout.arc(i)` and `Layout.edge(i)` to account for the missing line. Reject degenerate tangents between concentric or nested circles.

Check matching endpoints and unit tangent vectors at every join, including the seam. Validate the total signed turn and reject intersections or touches between nonadjacent segments. The SVG contains a single path using `M`, `L`, `A`, and `Z`. The inner loop winds opposite the outer loop, so the cutout reveals the background under the default nonzero fill rule.

The renderer preserves traversal order. The `viewBox` accounts for the grid, active circles, stroke, markers, and margin. Margin and stroke width must be nonnegative. A wider stroke reduces the visible opening of a cutout.

By default, `render_svg` places a white `<rect id="background">` before the `body` and `guides` groups. Its origin and dimensions match the full `viewBox`, including negative coordinates and margins. The CLI flag `--no-background` passes `background=False` to omit the rectangle. The glyph fill, stroke, guides, and bounds stay unchanged.

### Guide colors

The `--guides` flag adds a separate `guides` group alongside `body`. The `centers` group contains one line per accepted stage-two snap and a single `slot-axis` line when a slot is present. A closed slot uses its two cap centers. An open slot retains the axis from its cap center to the elbow of the equivalent closed slot, before the bend is fitted.

| Color | Meaning |
| --- | --- |
| Blue-gray | Regular grid lines or nested snap sites marked with `+` (square) or `Y` (triangle) |
| Teal | Initial circles |
| Royal blue | Alignment circle D. A solid dot marks its optional grid anchor. |
| Blue | Dashed original circle before shrinking, with a white dot at the original grid anchor |
| Orange | Selected center lines and concave circles, with squares at snap points |
| Red | Contacts between contour arcs and straight tangents |
| Pink | Half-turn correction circles E |
| Green | The bump approach, shoulder E, tip D, and their contact. C retains its orange snap color. |
| Purple | Slot geometry. The dashed normal ends at the large ring P. In `tip` and `diameter` modes P marks the tip. In `corner` mode a smaller ring marks the tip and a short line extends the slot side to P. A dashed line across an open mouth marks the removed edge. |

Stage 1 stores each retained circle and its grid point in foundation order. The renderer matches these records to the final circle indices after all insertions. Only reduced circles appear in the `original-pegs` group, with IDs `original-peg-i` and `original-snap-i`. They extend the guided viewBox as needed and do not affect the active circle count, center lines, or path.

### Metadata

Circle indices start at zero in the order of the `pegs` layer. Changing traversal can change these indices.

| Field | Meaning |
| --- | --- |
| `seed`, `rotationDirection` | Seed and construction direction |
| `gridMode`, `gridSites`, `gridBlocks` | Nested grids only. Mode `nest`, available site count, and number of nonempty sampling blocks including grouped remainder and boundary regions |
| `horizontalPair`, `pairMinPercent` | Requested first-stage horizontal pairing mode and minimum center span as a percentage of the grid width. Omitted when pairing is disabled. |
| `candidates` | Number of distinct sampled grid points |
| `foundation` | Number of sampled circles retained on the first contour |
| `pegs`, `active` | Final circle count including slots and turn corrections |
| `maxRPercent` | Target maximum radius as a percentage of the shorter grid span, before scaling |
| `ratioArray` | Six original input indices |
| `ratioType` | Selected radius series, defaulting to `chromatic` |
| `cycleRatio` | Frequency multiplier over 12 ascending pitch steps, recorded only for `chromatic` |
| `radiusMapping` | `direct` or `inverse` for every series |
| `radiusUnit` | Grid base radius in SVG units including `--r-scale` |
| `radiusRatios` | Six selected multipliers in ascending order, separated by spaces |
| `axialTangents` | True when `--axial-tangents` selects the axial search |
| `centerLineMode`, `radialOrigin` | `radial` or `radial-max` and the final index shared by all snap starts. The origin is absent when no snap fits. Both attributes are omitted in `all` mode. |
| `<snap start="…" end="…" target="…" x="…" y="…" axial="…"/>` | Initial circle pair, tangent circle index, contact coordinates, and whether the axial search secured at least one axial tangent at insertion |
| `alignment` on `<snap>` | Index of the extra equal-radius circle D, present only when both tangents at C were aligned by insertion |
| `anchorX`, `anchorY` on `<snap>` | Exact grid anchor of D, omitted for an off-grid fit |
| `supplementSnapType` | Present for `center-line`. Omission means `tangent`. |
| `supplements`, `supplementTargets` | Final indices of each E and its distance reference in matching order. The reference is B in `tangent` mode and C in `center-line` mode, including the 180° fallback. |
| `extensionStart`, `bumpSnap` | Indices of E and C. The tip D follows E immediately. |
| `cutoutStart`, `cutoutEnd` | Circle indices bounding the reference tangent |
| `cutoutRadiusSource`, `cutoutEndpoint` | Circle supplying r and endpoint where the normal starts |
| `snapType`, `slotSnapType` | Requested grid and slot snap modes, even when no slot fits |
| `slotMode`, `slotType` | Requested mode and actual result (`open`, `closed`, or `none`). Omitted in default closed mode to preserve existing SVG output. |
| `slotStart` | First of three consecutive open-slot circles. |
| `slotInnerBend`, `slotCap` | Indices of the violet semicircular bridge and the rounded end of the slot. |
| `slotOuterBend`, `slotTarget` | Indices of the magenta bend and the existing circle it touches via the outgoing tangent. |
| `slotAngle` | Interior angle of the open slot in degrees. |
| `slotBridgeRadius` | Selected radius b in `diameter` mode. The violet `slot-bridge-diameter` guide spans 2b. |
| `cutoutSnap` | Actual target on the slot, `tip` or `corner` |
| `cutoutX`, `cutoutY` | Target P |
| `cutoutTipX`, `cutoutTipY` | Semicircle tip |

## File creation and testing

Directory output uses `xylemical-<seed>.svg`. A batch with `-o mark.svg` uses `mark-<seed>.svg`. Explicit integer seeds and single literal filenames keep the seed on collision and append `-1`, `-2`, and so on. Other modes advance or redraw the seed. Exclusive creation protects files even if another process writes between the existence check and the write.

Run the suite from the project root.

```sh
python3 -m unittest discover -s tests -v
```

Tests cover both grids and traversal directions, all four tangent combinations, overlap and degeneracy, closure, snap visibility, half-turn corrections, bumps, cutouts, guides, background visibility, bounds, seed replay, and collision handling. The SVG tests reconstruct arc centers from the serialized commands and verify C1 continuity again after export.
