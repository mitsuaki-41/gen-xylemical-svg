# gen-xylemical-svg

Generates random SVG glyphs from circular arcs and straight tangents, inspired by Xylem typeface.

![Generated glyph shown side by side with and without construction guides](examples/preview0.png)

Python 3.10 or later is the requirement.

## Quick start

Run these commands from the project root.

```sh
python3 gen-xylemical-svg --seed 0
python3 gen-xylemical-svg --seed 0 --no-background -o output/noBackground.svg
python3 gen-xylemical-svg --seed random --count 10 -o output/batch/
python3 -m gen_xylemical_svg --grid-type triangle --r-ratio-type supergolden --seed 9 --guides
```

The default SVG has a dark glyph on a white background. Use `--no-background` alone for a transparent canvas. Add `--stroke --unfill` for outlines only.

The seed is optional. Run `python3 gen-xylemical-svg --count 1` to use the first available seed starting at 0. Running the command without arguments prints help.

Files go to `output/xylemical-<seed>.svg` by default. **Existing files are preserved.** Each run prints the paths it creates. To reproduce a glyph, use the seed stored in the SVG metadata with the same version and settings.

## Controls

| Option | Default | Effect |
| --- | --- | --- |
| `--cross-prob` | `62` | Chance per eligible center line of trying a notch. Use `0` for a convex outline. |
| `--center-line-mode` | `radial-max` | Select an origin with the most successful snaps, choose a random origin (`radial`), or use all sampled pairs (`all`). |
| `--axial-tangents` | off | Prefer horizontal or vertical notch tangents and allow a matching circle D. |
| `--supplement-snap-type` | `tangent` | Place correction circle E along the reversed incoming tangent or toward the next center (`center-line`). |
| `--slot-prob` | `38` | Percentage chance of trying a slot. |
| `--slot-type` | `closed` | Choose an enclosed hole (`closed`), a channel that opens toward the next circle (`open`), or a seeded choice (`random`). |
| `--bump-prob` | `100` | Percentage chance of trying a rounded bump. |
| `--rotation-direction` | `ccw` | Build counterclockwise or clockwise (`cw`). Direction can change circle placement and contact points. |
| `--grid-size`, `--grid-type`, `--grid-step` | `13x13`, `square`, `18` | Set columns × rows, lattice (`square` or `triangle`), and spacing. |
| `--grid-mode` | `regular` | Choose a uniform grid (`regular`) or seeded subdivisions (`nest`). |
| `--density` | `15` | Target percentage of grid points sampled for initial circles. Nested grids allow at most one sample per block. |
| `--snap-type` | `center` | Snap initial circle centers to grid points. Other choices are `horizontal-edge` (left/right), `vertical-edge` (top/bottom), and `edge` (both axes). |
| `--horizontal-pair` | off | Align equal circles at the top, bottom, or both ends of the initial contour. The flag alone selects a side by seed. |
| `--pair-min-percent` | `38` | Minimum center distance for each requested horizontal pair as a percentage of the full grid width (0–100). |
| `--slot-snap-type` | `diameter` | Align the rounded end (`tip`) or a bounding box corner (`corner`), or set depth from a sampled bridge diameter (`diameter`). |
| `--r-max-percent` | `24` | Target the largest radius as a percentage of the shorter grid span. Accepts numbers greater than 0 and up to 100. |
| `--r-type`, `--r-scale` | `grid-perfect`, `1.0` | Choose the base radius formula (`grid-perfect` or `area-equivalence`) and scale. |
| `--r-ratio-type` | `chromatic` | Choose `chromatic`, `golden`, `supergolden`, `primary-golden`, `primary-supergolden`, `natural`, or `prime`. |
| `--chromatic-cycle-ratio` | `4` | Frequency multiplier over 12 steps in `chromatic`. Accepts finite numbers above 1, including fractions. |
| `--r-mapping` | `direct` | Map any series to radii in direct or inverse proportion (`direct` or `inverse`). |
| `--r-ratio-array` | `"0 1 3 5 7 10"` | Quote six strictly increasing integers from 0 to 11. |
| `--no-background` | off | Omit the white background, including the margin and the area behind any cutout. |
| `--stroke` | off | Draw outlines around the glyph and its cutout. |
| `--unfill` | off | Remove the fill. Combine with `--stroke` for outlines only. |
| `--stroke-width` | `1.8` | Set the outline width in SVG units. |
| `--guides`, `--margin` | off, `18` | Show construction geometry and set padding on all sides. |
| `--count`, `-o` / `--out` | `1`, `./output/` | Set the number of new files and a destination directory or SVG filename. |

Enter percentages as numbers without a `%` suffix. For example, `--slot-prob 38.2` means 38.2%. Probabilities range from 0 to 100. For slots and bumps, `0` disables the feature and `100` always attempts placement when at least one notch has formed and enough circles remain. Placement still requires a valid fit.

## Notches and tangent direction

By default, a concave arc touches the segment between two initial centers where that segment crosses a grid line. Nested grids use the local construction lines inside each block.

Both radial modes draw center lines from a single initial contour circle. An orange dot marks the shared origin in the guides when a line fits. The purple slot axis is independent.

- `radial` picks the origin uniformly at random, then applies `--cross-prob` to each line from that circle. The origin stays fixed even if no lines fit.
- `radial-max` (default) applies `--cross-prob` to all pairs once. It then tries each eligible origin and keeps the result with the most successful snaps. Tied origins have an equal chance of selection. Testing every origin can take longer.

```sh
python3 gen-xylemical-svg --seed 9 --guides --center-line-mode all
python3 gen-xylemical-svg --seed 9 --guides --center-line-mode radial
python3 gen-xylemical-svg --seed 9 --guides --center-line-mode radial-max
```

Use `--axial-tangents` to favor horizontal and vertical tangents at the notch. The contact can then move off the grid. If only one tangent qualifies, the generator tries to add a circle D matching the neighbor on the diagonal side. A 90° turn at D takes priority. Diagonals can remain when space is limited.

Compare both modes with the same seed and initial circles.

```sh
python3 gen-xylemical-svg --seed 1462 --grid-mode nest --r-ratio-type golden --guides
python3 gen-xylemical-svg --seed 1462 --grid-mode nest --r-ratio-type golden --guides --axial-tangents
```

### Tight turns

A tight turn can change **A → C → B** into **A → E → C → B**. The letters follow the contour. E has the same radius as A.

- `tangent` places E back along the incoming tangent at 38% of the A–B center distance. A turns exactly 180°.
- `center-line` places E 38% of the way from A’s center to C’s center. If this would turn A past 180°, E moves along the reversed incoming tangent instead, keeping the same A–E distance.

If the pair does not fit, both radii decrease one level at a time while the A–E distance stays fixed. Seed 3 shows both placements in `center-line` mode.

```sh
python3 gen-xylemical-svg --seed 3 --supplement-snap-type center-line --guides
```

In the guides, blue circles mark D, blue dots mark exact grid anchors, and pink circles mark E.

## Horizontal tangents

Use `--horizontal-pair top` or `--horizontal-pair bottom` to give the initial outline a horizontal tangent between two equal circles. Use `both` for two separate pairs. Each pair can have its own radius. The flag alone is equivalent to `--horizontal-pair either`.

By default the centers must be at least 38% of the grid width apart. A 13-column square grid with a step of 18 spans 12 × 18 = 216 units, so the minimum is 82.08 units. Triangular grids use the horizontal pitch of √3/2 times the step. Nested grids use the same full frame width. Set `--pair-min-percent 0` to remove the distance limit.

```sh
python3 gen-xylemical-svg --seed 0 --horizontal-pair both --cross-prob 0 --guides
python3 gen-xylemical-svg --seed 0 --horizontal-pair both --guides
python3 gen-xylemical-svg --seed 0 --horizontal-pair both --pair-min-percent 62 --guides
```

The first command shows the initial contour. The second enables notches on other edges. The third increases the minimum span to 62% of the grid width. With `top` or `bottom`, the opposite edge remains available. With `either`, the selected side is protected. If a notch would disturb a protected tangent, the generator tries other contact points and edges for the same center line. Open slots in stage three can still reshape these tangents.

Pair placement can move anchors to other snap sites while keeping the sample count and the one-site limit per nested block. If the requested pairs cannot fit, generation reports an error. The `both` mode requires at least four sampled sites.

## Nested grids

In `--grid-mode nest`, the seed selects one of three layouts per block with equal probability. All blocks use the same radius series.

**Square.** Each full block has eight sites around a 3×3 grid, four sites in a 2×2 grid, or one central site.

On square grids, the seed places leftover rows and columns independently between full blocks or at either edge. For example, the extra column and row of a 13×13 grid can each occupy position 1, 4, 7, 10, or 13. Two leftover rows or columns stay together. These bands keep the original spacing.

For stage one, crossing bands form up to five sampling regions. The top, bottom, left, right, and center each allow one anchor. An edge or corner placement leaves four or three regions. On a 14×14 grid, the entire 2×2 intersection shares one draw, and each arm spans both rows or columns. A single band with no intersection gets one draw along its full length.

**Triangle.** Upward and downward equilateral triangles alternate across the rectangular frame. Each triangle has a side length of four grid steps and offers six sites (rows of 1, 2, and 3), three sites (1 and 2), or one site at the centroid.

Each interior triangle allows one initial anchor. At the boundary, only sites inside the frame remain. Triangles along the same side share one draw. A triangle touching two adjacent sides joins the corresponding corner draw. See the [interactive diagrams in Japanese](docs/triangle-nest.html).

```sh
python3 gen-xylemical-svg --grid-mode nest --grid-size 13x13 --guides --seed 1
python3 gen-xylemical-svg --grid-mode nest --grid-size 12x12 --grid-type triangle --guides --seed 0
```

Stage one samples **at most one site per block**. Each nonempty remainder, side, or corner region counts as one block. Every block has the same chance of selection, regardless of its subdivision. The generator then picks one site at random within each selected block. At least two nonempty blocks are required.

With `--guides`, each available snap site appears as a `+` on the square grid or a `Y` on the triangular grid. The same seed keeps the block layout fixed when density changes.

## Density and visible circles

On a regular 13×13 grid, the default `--density 15` samples 25 sites. Use `--density 100` to try all 169. In `nest` mode, the generator calculates the target from all sites after subdivision and clipping, then limits the first stage to between two samples and the number of nonempty blocks. At 100% it tries one site in every block. Only circles with an exposed arc on the initial contour enter the next stage, so the number of visible circles can vary.

Use `--guides` to inspect the chosen circles. Unused circles stay hidden. SVG metadata records the sampled site count in `candidates`, the initial contour count in `foundation`, and the final count including any slot in `active`. Nested grids also record the available sites in `gridSites` and nonempty blocks in `gridBlocks`.

## Six available circle sizes

The first stage repeats a size on at least one adjacent pair. Its circles stay within the five largest sizes, even after turn corrections. Later stages can use the smallest size for new circles. Each circle snapped to a center line in stage two has a strictly smaller radius than the next circle along the outline. An open slot can also use a separate bridge radius.

All seven series support `--r-mapping direct` and `--r-mapping inverse`. In direct mode, doubling a series value doubles the radius. In inverse mode, doubling it halves the radius. Both modes keep the same smallest and largest radii. The four intermediate sizes can change.

The default `chromatic` series treats the six input pitches as a hexatonic scale. Here `direct` follows frequency and `inverse` follows string length at fixed tension and linear density. The default cycle multiplies the radius by 4 over twelve steps, doubling it every six steps. The default array spans ten steps, so the largest radius is about 3.17 times the smallest in either mapping.

Use `--chromatic-cycle-ratio 2` for a standard octave or `--chromatic-cycle-ratio 6.5` to reproduce the 0.4.0 defaults with direct mapping. Omit this option for other series.

Compare both mappings with the same seed and radius series.

```sh
python3 gen-xylemical-svg --seed 0 --guides --r-ratio-type golden --r-mapping direct
python3 gen-xylemical-svg --seed 0 --guides --r-ratio-type golden --r-mapping inverse
```

The generator fits the largest radius to the `--r-max-percent` target on the shorter grid span. On the default 13×13 grid, the radii range from about 16.04 to 50.91 SVG units. Use `--r-scale 0.5` to halve all radii after selection.

SVG metadata records the series in `ratioType`, the mapping in `radiusMapping`, and the original input in `ratioArray`. For `chromatic`, it also records `cycleRatio`. Multiply each entry in `radiusRatios` by `radiusUnit` to recover the selected radii in ascending order.

Only the bridge of an open slot can use a radius outside the six selected sizes. In `diameter` mode, the bridge radius can come from earlier entries in the series. In `tip` and `corner` modes its diameter equals the gap between the wall and the edge.

## Slots, bumps, and guides

A closed slot cuts a hole in the glyph. An open slot curves toward the next circle on the outline. A bump adds two rounded arcs before a concave arc. Its tip circle can touch the preceding foundation circle, but their interiors stay separate. These commands generate a closed slot and an open slot with a bump.

```sh
python3 gen-xylemical-svg --seed 8 --slot-prob 100 --bump-prob 0 --slot-snap-type tip --guides
python3 gen-xylemical-svg --seed 5 --slot-type open --slot-prob 100 --guides
```

The default `diameter` mode sets slot depth from a sampled bridge diameter plus the radius of the rounded end. Use `--slot-snap-type tip` to align the tip of that end with the target or `--slot-snap-type corner` to align a corner of the slot’s bounding rectangle.

With `--guides`, orange lines show the circle pairs used for notches, a purple axis shows the slot direction, and green arcs mark a bump. Dashed blue circles show the original sizes of circles that shrank during construction. Use `--unfill --guides` to display only the guides.

## Seeds and batches

With other options present, omitting `--seed` starts at 0 and skips occupied filenames. A fixed seed such as `--seed 42` starts at 42 and increases by one per file. A filename collision adds a numeric suffix to preserve the requested seed.

Use `--seed increment 42` or `--seed decrement 42` to skip occupied filenames in either direction. Without a starting number, these modes start at 1 and −1 respectively. `--seed random` draws a fresh seed for each file.

See the [development guide](DEVELOPMENT.md) for geometry, guide colors, metadata, and tests, or the [changelog](CHANGELOG.md) for version differences.

## License

The source code uses the [MIT License](LICENSE.md). Generated SVGs are dedicated to the public domain under [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/).
