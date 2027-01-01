# Changelog

## 0.4.2 — 2027-1-1

- Changed the defaults to `--chromatic-cycle-ratio 4`, `--center-line-mode radial-max` and `--bump-prob 100`. Density remains at 15%. Existing seeds can produce different contours.
- Added `--center-line-mode radial-max` to fit every eligible origin and select the one with the most accepted snaps. A seeded uniform draw resolves ties.
- Added `--center-line-mode radial` to choose one initial contour circle uniformly before applying `--cross-prob` to its outgoing lines. The origin stays fixed throughout fitting. Guides mark the shared center with an orange dot. Use `all` to preserve the earlier pair selection.
- Restored grid crossings as the default contact positions for stage-two notches. The new `--axial-tangents` flag selects the direction entropy search and enables alignment circle D. A 90° turn at D takes priority over an oblique grid snap.
- Added `--supplement-snap-type center-line` to place E 38% of the way from A to C in the original order A → C → B. Turns exceeding 180° use the reversed incoming tangent at the same distance. The default `tangent` mode uses 38% of AB. Both modes shrink A and E together when needed.
- SVG metadata records the selected mode in `axialTangents` and the reference circle indices in `supplementTargets`. Existing seeds can produce different contours.
- Bump tips can touch the preceding foundation circle without overlapping its interior.
- Stage two now retries other contacts and edges on the same center line when a turn correction would break a protected horizontal tangent.
- Added `--horizontal-pair` to align equal-radius circles along the top, bottom, or both horizontal supports of the initial contour. The flag alone selects a side by seed. The new `--pair-min-percent` option sets the minimum center distance, defaulting to 38% of the full grid width. Stage two keeps the selected tangents intact. Open slots can still reshape them in stage three.
- Added `--grid-mode nest` for seeded subdivisions. Square blocks use 3×3, 2×2, or 1×1 layouts. Guides mark all snap sites with a plus sign on square grids and a Y on triangular grids. The default `regular` mode keeps the original grid.
- Triangular nests alternate upward and downward equilateral triangles with six, three, or one candidate site.
- The rectangular frame limits the first draw to one anchor per side, corner, and interior triangle.
- Stage one now samples at most one anchor per nested block. All nonempty blocks have equal selection probability. SVG metadata records their count in `gridBlocks`.
- Square nests now use the seed to place leftover rows and columns independently at block boundaries, including either edge.
- Stage one samples at most one anchor from each arm and the intersection of the leftover bands, including two-row and two-column bands. A lone band counts as one sampling block.
- Removed the center anchor from full 3×3 square nests. Remainder sites stay available.

## 0.4.1 — 2026-12-31

- Renamed `--r-cycle-ratio` to `--chromatic-cycle-ratio` and changed the default from 6.5 to 6.
- Added `--r-mapping direct|inverse` for all seven radius series. The default `direct` preserves the original radii. The `inverse` option takes scaled reciprocals while preserving the smallest and largest radii. SVG metadata records `radiusMapping` for every series.
- Replaced the experimental `--chromatic-mapping frequency` and `--chromatic-mapping string-length` with `--r-mapping direct` and `--r-mapping inverse`, respectively. Only `chromatic` accepts `--chromatic-cycle-ratio`.

## 0.4.0 — 2026-12-31

- Added `chromatic` as the default `--r-ratio-type`. Radii follow frequency ratios directly in input pitch order. SVG metadata keeps the input pitches in `ratioArray`. Use `--r-ratio-type golden` for the previous default spacing.
- Added `--r-cycle-ratio` to set the chromatic frequency and radius multiplier over twelve pitch steps. The default is 6.5 on all grids. A value of 2 gives one octave. SVG metadata records the multiplier in `cycleRatio`.
- Removed `--r-divisor` and the experimental `--r-power` option, including `auto`. The six existing series retain their arithmetic mean settings. SVG metadata records the series in `ratioType` and omits divisor and power fields.
- Restricted `--r-ratio-array` to six strictly increasing integers from 0 through 11. Automatic shifts for the radius target can still select later terms.

## 0.3.4 — 2026-12-30

- Replaced `--r-divisor 66-over-sum` with `78-over-sum`. Each requested index contributes its value plus one, so index 0 has weight 1. The default divisor mode remains `chromatic`.

## 0.3.3 — 2026-12-29

- Renamed the `--slot-snap-type` values from `center`, `rectangle`, and `adaptive` to `tip`, `corner`, and `diameter`, respectively. The default is now called `diameter`. SVG metadata uses the new names in `slotSnapType`. Slot geometry is unchanged.

## 0.3.2 — 2026-12-29

- Changed the default `--r-divisor` to `chromatic`. A 12-step cycle with six intervals gives D = 2. The default array produces the same radii as in 0.3.1. Use `mean-gap` to retain the previous behavior for custom arrays.
- Added `rms-gap` and `geometric-gap` to calculate D from the root mean square or geometric mean of the five adjacent index gaps.

## 0.3.1 — 2026-12-29

- Added `--r-divisor` for the four exponential radius series. The default `mean-gap` uses the average index gap. Choose `66-over-sum` to reproduce the previous calculation. SVG metadata records the mode in `ratioDivisor`.
- Removed automatic shrinking when the initial radius selection exceeds `--r-max-percent`. The SVG records the grid base radius including `--r-scale` in `radiusUnit`.

## 0.2.0 — 2026-12-28

- Changed the default `--density` from 24 to 15. A 13×13 grid now samples 25 sites by default.
- Added a white background covering the full SVG viewBox. Use `--no-background` for transparent output.
- Set `--snap-type` to `center` by default. Pass `--snap-type vertical-edge` for top and bottom alignment.
- Kept first-stage circles within the five largest selected radii during turn corrections. Existing seeds can produce different contours.
- Changed `--density` to sample distinct sites across the full grid. The initial contour and two-circle fallback no longer reserve corners. Unused candidates stay out of the guides. SVG metadata records `candidates` and `foundation` alongside the final `active` count. Existing seeds can produce different outlines.
- Renamed `--r-multiplier` to `--r-scale`. The default remains 1.0. Scaling applies after radius selection.
- Changed `golden` and `supergolden` to use the square roots of 1.272 and 1.2106 as step factors. Added `primary-golden` and `primary-supergolden` using the twelfth roots of the same bases with exponents `p - 2`. The first prime, 2, gives a multiplier of 1. Existing seeds can produce different shapes.
- Added `--r-ratio-array "0 1 3 5 7 10"` as the default radius selection. The six indices shift together to follow `--r-max-percent`. Pass `"0 1 2 3 4 5"` for the previous consecutive spacing. The SVG records the requested indices in `ratioArray`.
- Simplified center lines in `--guides` to the accepted stage-two pairs and one longitudinal axis per slot.
- Fixed missed bumps on short approaches, including clockwise seeds 0 and 2. Both directions now retry the available heights and positions after the initial placement attempts fail.
- Require each stage-two snapped circle to be strictly smaller than the next circle along the contour. Recheck the limit after turn corrections and open slot placement.
- Renamed the triangular grid option from `--grid-type axonometric` to `--grid-type triangle`. SVG metadata now uses `grid="triangle"`. Grid geometry is unchanged.
- Set `--r-max-percent` to 24 by default. The previous spelling `--max-r-percent` remains an alias.
- Select six radii using the shorter grid span. The initial outline draws from the five largest levels without additional span cutoffs. New circles in later stages can use the smallest level. The slot bridge may use a smaller series entry in adaptive mode or a fitted radius in the two fixed snap modes. SVG metadata records the six multipliers in `radiusRatios`. Existing seeds may produce different shapes.
- Require the bump tip D to be larger than the stage-two circle C. The shoulder E remains larger than D.
- Made `adaptive` the default for `--slot-snap-type`. Pass `--slot-snap-type center` for the original tip alignment.
- Rebuilt bumps around existing stage-two snaps. The shoulder E has a larger radius than the tip D. The two arcs meet at a single contact with a continuous tangent. The approach runs parallel to the snap’s center line. The SVG records the reused circle as `bumpSnap`.
- Replaced the on/off arguments for stroke and fill with standalone `--stroke` and `--unfill` flags. The default remains a filled glyph without a stroke.
- Added `--slot-snap-type adaptive` for open and closed slots. A seeded choice of bridge diameter determines the distance from the outer edge to the slot tip.
- Added `--slot-type open` for a three-circle channel. The bend uses the radius one level below the selected outer circle and connects directly to the next circle on the outline. Their common tangent determines the opening angle. SVG metadata includes `slotTarget` and `slotAngle`. The `random` mode makes a seeded choice of slot types. The default slot type remains `closed`.
- Removed support for the `%` suffix on probability options. All numeric arguments now require plain numbers.
- Added `--slot-prob` and `--bump-prob` with defaults of 38% and 62%. The previous probabilities were 65% and 40% respectively.
- Added `--slot-snap-type center` to snap the longitudinal tip of a slot. The SVG records this as `cutoutSnap="tip"`. Use `--slot-snap-type rectangle` for the previous bounding corner behavior.
- Added dashed original circles and markers at their initial grid points to `--guides` when a turn correction reduces a radius.

## 0.1.1 — 2026-12-26

- Fixed `--snap-type edge` frequently producing the same placement as `vertical-edge`. It now mixes both axes even with only two circles. Existing seeds can produce different shapes in `edge` mode.
- Added `--snap-type horizontal-edge` for left and right extrema and `--snap-type vertical-edge` for top and bottom extrema on both grid types. The default remains `center`.

## 0.1.0 — 2026-12-26

- Raised the default `--cross-prob` from 38% to 62%. Pass `--cross-prob 38` to reproduce the 0.0.12 default with the same seed and settings.
- Updated the gallery for the new default. Moved construction details and testing instructions to [DEVELOPMENT.md](DEVELOPMENT.md) and shortened the [README](README.md).
- Translated the documentation and change history into English.

## 0.0.12 — 2026-12-26

- Applied `--rotation-direction` from the first construction stage. Traversal order determines radius assignment, snap points, and half-turn corrections.
- Changed the shapes produced by the default `ccw` direction. Use `cw` with the same settings to reproduce 0.0.11 shapes.
- Moved direction selection in the Python API to `generate(..., rotation_direction="cw")`. The renderer preserves the constructed path order.

## 0.0.11 — 2026-12-26

- Changed the defaults to `--grid-size 13x13` and `--r-type grid-perfect`.
- Added `--rotation-direction` for SVG export, defaulting to counterclockwise (`ccw`). In this release, switching to `cw` preserved the starting point and shape. The inner loop always wound opposite the outer loop.

## 0.0.10 — 2026-12-26

- Fixed a 249.28° convex arc at the closing seam for seed 63 on a 12×12 square grid with `grid-perfect`, `golden`, and a 40% snap probability.
- Added retries for failed corrections and full contour checks after corrections and bumps. A convex 180° turn with its center inside the outline now requires an equal-radius successor.

## 0.0.9 — 2026-12-26

- Moved the cutout anchor to the outer-facing corner of its oriented bounding rectangle. This corner lies where an extended side meets the perpendicular through the semicircle tip.
- Added distinct guide markers for the corner and tip. Metadata records the corner in `cutoutX` and `cutoutY` and the tip in `cutoutTipX` and `cutoutTipY`.

## 0.0.8 — 2026-12-26

- Changed the defaults to `--cross-prob 38` and `--density 24`.
- Placed cutouts parallel to an outer tangent. The semicircle tip sat one adjacent circle radius inward from a tangent endpoint. The center spacing was 38% or 24% of the tangent length.
- Added the reference tangent, inward normal, and tip position to guides and SVG metadata.

## 0.0.7 — 2026-12-26

- Excluded center lines with second-stage snaps from cutout placement. If no other line could accommodate the cutout, the outer contour remained intact.

## 0.0.6 — 2026-12-26

- Snapped concave arcs to intersections between grid lines and initial circle center lines. Merged contiguous axonometric diagonals to simplify crossing searches and guide output.
- Selected cutout center spacing from 38% or 24% of the reference segment length and randomized placement within its endpoints.
- Fixed correction distance AC at 24% of the original AB distance. Failed placements reduced the radii of A and C together by one level per retry.
- Added `--r-ratio-type` and retained `--ratio-type` as an alias. These construction changes affected shapes generated from earlier seeds.

## 0.0.5 — 2026-12-26

- Changed `--cross-prob` to a percentage from 0 to 100 with a 40% default. The previous value `0.24` became `24` or `24%`. Under the new convention, `0.24` means 0.24%.
- Placed equal-radius circle C along the reverse incoming tangent when a center-line placement would make A turn more than 180°. This produces an exact half-turn.
- Shortened AC progressively when correction at a fixed distance failed. Fixed a missing correction circle for seed 107 on a 17×17 axonometric grid with prime radii and a 24% snap probability. Added an example and regression test.

## 0.0.4 — 2026-12-26

- Restricted the first stage to external tangents. The second stage sampled every pair of initial circles independently using `--cross-prob`. Guides and SVG metadata recorded multiple contacts.
- Added an equal-radius circle 24% of the way to the next center when a circle centered inside the contour turned at least 180°. Rebuilt the path after insertion.
- Removed branches and retained rounded bumps. Kept both cutout tips within the reference center segment.
- Added `--r-type`, `--ratio-type`, and `--snap-type`, defaulting to `area-equivalence`, `golden`, and `center`. These changes affected shapes generated from earlier seeds.
- Started at seed 0 when `--seed` was omitted and skipped occupied filenames. Limited standard output to saved paths.

## 0.0.3 — 2026-12-25

- Replaced `--fill-rule` with `--stroke`, `--fill`, and `--stroke-width`. Defaults enabled fill, disabled stroke, and set stroke width to 1.8.
- Added branches and bumps with C1 continuity along the outer contour.
- Added a third stage that placed two small circles on an initial center line and formed a cutout with a reverse-wound inner loop.
- Added construction guides and metadata for branches, bumps, and cutouts.

## 0.0.2 — 2026-12-25

- Added runs of equal-radius circles. Separated grid snapping at circle extrema from arc snapping along center lines. Removed grid snapping at circle centers.
- Verified contact between visible arcs and reference segments. Preserved convex outlines at `--cross-prob 0`.
- Removed unused circles. Displayed every pair’s center line and the active contacts. Used density as a target for the number of contour circles.
- Renamed `--grid` to `--grid-size`. Added `increment`, `decrement`, and `random` seed modes.
- Adopted exclusive file creation so batches could produce the requested number of new files while preserving existing SVGs.

## 0.0.1 — 2026-12-25

- Introduced a Python standard-library CLI for procedural SVG generation.
- Added square and axonometric grids, seven radius ratios, and snapping at centers, extrema, and intermediate lines.
- Implemented directed common tangents, consistent closure, and intersection and contact checks for nonadjacent segments.
- Added seed recording, batch generation, filled and stroked output, a separate guide layer, and automatic bounds with padding.
- Included examples for both grids and tests that verify tangency after SVG serialization.
