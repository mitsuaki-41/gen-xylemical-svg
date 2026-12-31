# Development guide

[Usage](README.md) · [Change history](CHANGELOG.md)

The generator uses the Python standard library.

## Code and entry points

| Module in `src/gen_xylemical_svg/` | Responsibility |
| --- | --- |
| `cli.py` | Parse arguments, choose seeds, and create files exclusively. |
| `layout.py` | Place circles, select snap points, correct turns, and fit bumps and cutouts. |
| `geometry.py` | Compute tangents and arcs, check intersections, and validate closed contours. |
| `render_svg.py` | Serialize the background, contours, guides, bounds, and metadata. |

At the project root, `xylemical-svg` links to the launcher and `gen_xylemical_svg` links to the source package. Without symlink support, run `python3 gen-xylemical-svg` from the root or `python3 -m gen_xylemical_svg` from `src/`. Both commands print help without arguments.

All numeric CLI arguments reject a trailing percent sign. The CLI divides `--cross-prob`, `--slot-prob`, and `--bump-prob` by 100 before calling `generate`. The Python API accepts probabilities from 0 to 1. Density stays in percentage units.

```python
from gen_xylemical_svg.layout import Grid, generate
from gen_xylemical_svg.render_svg import render_svg

layout = generate(Grid(), density=15, prob=0.62, seed=15, rotation_direction="ccw",
                  slot_prob=0.38, bump_prob=0.62)
svg = render_svg(layout, 15, guides=True)
```

## Grid and radius series

Both grid dimensions must be at least 2. With positive neighbor spacing G, a square grid places points at (iG, jG). The triangular grid (`triangle`) has horizontal pitch √3G/2 and vertical pitch G. Odd columns shift down by G/2.

The base radius equals G times the coefficient below times the positive `--r-scale`.

| `--r-type` | Square | Triangular (`triangle`) |
| --- | --- | --- |
| `grid-perfect` | 1/(2√2) | √3/6 |
| `area-equivalence` | 0.3536 | 0.2625 |

The six entries in `--r-ratio-array` are strictly increasing integers from 0 to 11. The generator preserves their order in the input and SVG metadata. All seven series support `--r-mapping`.

Each series fits its largest radius to `--r-max-percent` of the shorter grid span, preferring the smaller radius in a tie. The six non-chromatic series add the same integer shift k ≥ 0 to each input index. The shifted indices can exceed 11. In the primary series, the shift selects prime indices before the generator subtracts 2 from each prime.

Measure the span as the smaller of (columns − 1) × horizontal pitch and (rows − 1) × G. Turn corrections and slot bends move down one selected level, skipping omitted terms.

The CLI uses `argparse.SUPPRESS` for `--chromatic-cycle-ratio` to reject explicit values for other series, including the default value.

Let n be the zero-based series index and p the corresponding prime in 2, 3, 5, 7, 11, …. For `chromatic`, C is the finite multiplier from `--chromatic-cycle-ratio`, greater than 1 and defaulting to 6 on every grid.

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

Density must be greater than 0 and at most 100. Sample `floor(cols × rows × density / 100 + 0.5)` distinct sites. A 13×13 grid gives 25 sites at the CLI default of 15% and 4 at 2.5%. At least two sites are required. The same count sets the budget for the contour, including later snaps, bumps, and slots. Turn corrections can exceed the budget.

## Stage 1 — Construct the convex outline

Sample grid indices without replacement across all rows and columns, then convert them to lattice coordinates. Keep the sites fixed across fitting attempts. Reversing their order for counterclockwise traversal changes which sites receive each random radius and snap direction. Each candidate draws its radius uniformly from levels 2 through 6. The same five levels apply to the fallback and to any later resizing of these circles. New notch and slot circles can use level 1.

Start at the rightmost point of the candidate disks. Rotate the outward normal in the selected direction to find successive supporting tangents. For disks A and B, a common external tangent has unit normal n satisfying `n · (B.center − A.center) = A.radius − B.radius`. At a shared support, choose the farthest contact along the tangent. This skips circles with no exposed arc. Only retained circles supply center lines for stage two and appear in the guides.

Retry radii and snap directions on the same sites when the outline fails the geometry checks or lacks an adjacent equal-radius pair. After 32 unsuccessful attempts, use the first sampled site in traversal order and the sampled site farthest from it. This two-circle fallback also handles a sample of exactly two sites. Both circles share a radius drawn from the five larger levels.

The `--snap-type` option selects the point on each initial circle that coincides with a grid point. The axis runs from the center to the extremum in SVG coordinates on both grids.

| Mode | Eligible points on a circle with center (x, y) and radius r |
| --- | --- |
| `center` (default) | (x, y) |
| `edge` | A mix of horizontal and vertical extrema |
| `horizontal-edge` | Left or right, (x ± r, y) |
| `vertical-edge` | Top or bottom, (x, y ± r) |

In `edge` mode each candidate draws from all four extrema. An accepted contour with at least four initial circles must use all four directions. Three circles use distinct directions. The two-circle fallback uses one of each axis. Directional modes draw from the two extrema on the chosen axis. Later arcs can touch center lines at any angle.

All initial circles turn in the same direction and use external tangents. Reversing traversal can change the assigned radii, subsequent pair selections, and final contacts. A two-circle outline can retain the same shape in either direction.

## Stage 2 — Snap concave arcs to center lines

For n initial circles, the generator samples each of the n(n−1)/2 unordered pairs once, including nonadjacent pairs. The default probability is 62% per pair. Sampling happens before geometric rejection. At 100% every pair enters the candidate list. At 0% the convex outline remains intact. A bump or cutout requires at least one accepted snap.

1. Intersect the open segment between the two centers with grid lines. Square grids use horizontal and vertical lines. Triangular grids use vertical lines and both diagonal families. Merge coincident crossings and ignore collinear grid lines.
2. Prefer an available contour edge roughly parallel to the center line. Try crossings nearest a random fraction between 28% and 72%, then 50%, 25%, and 75%. Measure from the first center for `cw` and the second for `ccw`.
3. Let C be the new circle and F the next circle in traversal order, wrapping to the first circle at the closing edge. Require `rC < rF`. Skip the edge if F already has the smallest available radius. Among levels smaller than F, choose one between 28% and 85% of the current mean radius. If none fall in that range, use the smallest level.
4. Offset the new circle center by one radius along the normal at the crossing. Join the concave arc to its neighbors with internal tangents. The crossing must lie strictly inside the visible arc.
5. Rebuild the contour and check all prior contacts. Recheck the radius limit whenever a turn correction or an open slot changes the next circle. Reject invalid candidates and skip the insertion if none fit.

### Correct half-turns

For each circle A, let B be the next circle in the chosen direction. Check the closing edge as well. The correction pass visits indices in reverse order so insertions leave the remaining indices valid. A convex sweep of at least 180° with A’s center inside the contour triggers an attempt to add a circle C of the same radius.

- Keep the distance AC at 38% of the original center distance AB. First try C on AB. The external tangent of equal circles is parallel to AC, so moving C along AB cannot change the turn angle.
- If the resulting sweep exceeds 180°, place C on the ray opposite the incoming tangent to obtain exactly 180°.
- If tangency, intersection, or snap checks fail, reduce A and C together by one selected level and recompute the incoming tangent. Stop at level 2 to preserve the minimum radius of A. Keep A’s center and existing snap points fixed. A resized circle can lose its initial alignment in any edge mode.
- If all sizes fail, retry with half the clearance for the auxiliary parallel contours. The actual contour still has to pass every geometry check. If necessary, replay the selected pairs and keep only correctable insertions.

After correction and again after adding a bump, check the whole loop. An interior-centered convex arc may sweep at most 180°. During these stages, an exact half-turn requires the following circle to have the same radius and turn direction.

With seed 31 and the settings below, the correction reduces the multiplier for circles 3 and 4 from 11 to 5. Circle 4 sits 38% of the distance from 3 to 5.

```sh
python3 gen-xylemical-svg --grid-size 17x17 --density 24 --r-max-percent 25 --guides --cross-prob 24 --grid-type triangle --r-ratio-type prime --r-ratio-array "0 1 2 3 4 5" --seed 31 --rotation-direction cw --snap-type center --slot-snap-type corner --slot-prob 65 --bump-prob 40
```

### Fit a bump to a stage-two snap

Select an existing concave circle C snapped to the center line AB. Keep its radius, center, and original snap point. Insert shoulder E and tip D immediately before C. Form all ascending pairs of selected radii above the radius of C. Try them in seeded random order, assigning the smaller value to D and the larger to E. Skip C if fewer than two larger levels exist. Skip placements that would split a half-turn correction.

The tangent at the snap point on C supplies the directed axis parallel to AB. Draw the incoming tangent from the preceding circle along that axis and place the center of E one shoulder radius outward from the line. Let S be the sum of the E and D radii. For a bump height H, move from E by √(H(2S − H)) along the axis and S − H inward to locate D. The centers are exactly S apart.

E and D turn in opposite directions and share a single external contact. Emit adjacent arc commands at that point and use an internal tangent from D to C. Check all earlier snap points and both clearance contours. Subsequent open slots preserve the approach to E, the E–D contact, and the D–C tangent.

The first pass samples one height and approach length per radius pair. If every placement fails, a second pass tries all three heights (38%, 62%, and 85% of D’s radius) without another probability draw. For each height, the perpendicular separation of D and C is fixed. Resolve the required center distance along the approach axis to bound the length of the incoming tangent. Check the shortest permitted length (half a grid step), the midpoint, and a position at or near the far limit. Each candidate still passes the same contact, clearance, and return checks.

### Feature probabilities

After at least one successful snap, the generator tries a bump with probability 62% if the budget has room for two more circles. It then checks the remaining budget and tries a slot with probability 38%. Closed slots need two circles and open slots need three. Each feature gets at most one probability draw per glyph. Both draws use the seeded random stream, so a bump attempt can affect the subsequent slot draw and available space.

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
| Teal | Initial circles |
| Blue | Dashed original circle before shrinking, with a white dot at the original grid anchor |
| Orange | Selected center lines and concave circles, with squares at snap points |
| Red | Contacts between contour arcs and straight tangents |
| Pink | Correction circles C |
| Green | The bump approach, shoulder E, tip D, and their contact. C retains its orange snap color. |
| Purple | Slot geometry. The dashed normal ends at the large ring P. In `tip` and `diameter` modes P marks the tip. In `corner` mode a smaller ring marks the tip and a short line extends the slot side to P. A dashed line across an open mouth marks the removed edge. |

Stage 1 stores each retained circle and its grid point in foundation order. The renderer matches these records to the final circle indices after all insertions. Only reduced circles appear in the `original-pegs` group, with IDs `original-peg-i` and `original-snap-i`. They extend the guided viewBox as needed and do not affect the active circle count, center lines, or path.

### Metadata

Circle indices start at zero in the order of the `pegs` layer. Changing traversal can change these indices.

| Field | Meaning |
| --- | --- |
| `seed`, `rotationDirection` | Seed and construction direction |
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
| `<snap start="…" end="…" target="…" x="…" y="…"/>` | Initial circle pair, tangent circle index, and snap coordinates |
| `supplements` | Correction circle indices |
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
