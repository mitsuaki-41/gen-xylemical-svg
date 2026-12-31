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
| `--cross-prob` | `62` | Chance per circle pair of trying a notch. Use `0` for a convex outline. |
| `--slot-prob` | `38` | Percentage chance of trying a slot. |
| `--slot-type` | `closed` | Choose an enclosed hole (`closed`), a channel that opens toward the next circle (`open`), or a seeded choice (`random`). |
| `--bump-prob` | `62` | Percentage chance of trying a rounded bump. |
| `--rotation-direction` | `ccw` | Build counterclockwise or clockwise (`cw`). Direction can change circle placement and contact points. |
| `--grid-size`, `--grid-type`, `--grid-step` | `13x13`, `square`, `18` | Set columns × rows, lattice (`square` or `triangle`), and spacing. |
| `--density` | `15` | Percentage of grid points sampled for initial circles. |
| `--snap-type` | `center` | Snap initial circle centers to grid points. Other choices are `horizontal-edge` (left/right), `vertical-edge` (top/bottom), and `edge` (both axes). |
| `--slot-snap-type` | `diameter` | Align the rounded end (`tip`) or a bounding box corner (`corner`), or set depth from a sampled bridge diameter (`diameter`). |
| `--r-max-percent` | `24` | Target the largest radius as a percentage of the shorter grid span. Accepts numbers greater than 0 and up to 100. |
| `--r-type`, `--r-scale` | `grid-perfect`, `1.0` | Choose the base radius formula (`grid-perfect` or `area-equivalence`) and scale. |
| `--r-ratio-type` | `chromatic` | Choose `chromatic`, `golden`, `supergolden`, `primary-golden`, `primary-supergolden`, `natural`, or `prime`. |
| `--chromatic-cycle-ratio` | `6` | Frequency multiplier over 12 steps in `chromatic`. Accepts finite numbers above 1, including fractions. |
| `--r-mapping` | `direct` | Map any series to radii in direct or inverse proportion (`direct` or `inverse`). |
| `--r-ratio-array` | `"0 1 3 5 7 10"` | Quote six strictly increasing integers from 0 to 11. |
| `--no-background` | off | Omit the white background, including the margin and the area behind any cutout. |
| `--stroke` | off | Draw outlines around the glyph and its cutout. |
| `--unfill` | off | Remove the fill. Combine with `--stroke` for outlines only. |
| `--stroke-width` | `1.8` | Set the outline width in SVG units. |
| `--guides`, `--margin` | off, `18` | Show construction geometry and set padding on all sides. |
| `--count`, `-o` / `--out` | `1`, `./output/` | Set the number of new files and a destination directory or SVG filename. |

Enter percentages as numbers without a `%` suffix. For example, `--slot-prob 38.2` means 38.2%. Probabilities range from 0 to 100. For slots and bumps, `0` disables the feature and `100` always attempts placement when at least one notch has formed and enough circles remain. Placement still requires a valid fit.

## Density and visible circles

The generator samples distinct points across the entire grid. On a 13×13 grid, the default `--density 15` samples 25 sites. Use `--density 100` to try all 169. At least two sites are required. Only circles with an exposed arc on the initial contour enter the next stage, so the number of visible circles can vary.

Use `--guides` to inspect the chosen circles. Unused candidates stay hidden. SVG metadata records the sampled site count in `candidates`, the initial contour count in `foundation`, and the final count including any slot in `active`.

## Six available circle sizes

The first stage repeats a size on at least one adjacent pair. Its circles stay within the five largest sizes, even after turn corrections. Later stages can use the smallest size for new circles. Each circle snapped to a center line in stage two has a strictly smaller radius than the next circle along the outline. An open slot can also use a separate bridge radius.

All seven series support `--r-mapping direct` and `--r-mapping inverse`. In direct mode, doubling a series value doubles the radius. In inverse mode, doubling it halves the radius. Both modes keep the same smallest and largest radii. The four intermediate sizes can change.

The default `chromatic` series treats the six input pitches as a hexatonic scale. Here `direct` follows frequency and `inverse` follows string length at fixed tension and linear density. The frequency multiplier defaults to 6 over twelve steps. The default array spans ten steps, so the largest radius is about 4.45 times the smallest in either mode.

Use `--chromatic-cycle-ratio 2` for a standard octave or `--chromatic-cycle-ratio 6.5` to reproduce the 0.4.0 defaults with direct mapping. Omit this option for other series.

Compare both mappings with the same seed and radius series.

```sh
python3 gen-xylemical-svg --seed 0 --guides --r-ratio-type golden --r-mapping direct
python3 gen-xylemical-svg --seed 0 --guides --r-ratio-type golden --r-mapping inverse
```

The generator fits the largest radius to the `--r-max-percent` target on the shorter grid span. On the default 13×13 grid, the radii range from about 11.56 to 51.47 SVG units. Use `--r-scale 0.5` to halve all radii after selection.

SVG metadata records the series in `ratioType`, the mapping in `radiusMapping`, and the original input in `ratioArray`. For `chromatic`, it also records `cycleRatio`. Multiply each entry in `radiusRatios` by `radiusUnit` to recover the selected radii in ascending order.

Only the bridge of an open slot can use a radius outside the six selected sizes. In `diameter` mode, the bridge radius can come from earlier entries in the series. In `tip` and `corner` modes its diameter equals the gap between the wall and the edge.

## Slots, bumps, and guides

A closed slot cuts a hole in the glyph. An open slot curves toward the next circle on the outline. A bump adds two rounded arcs before a concave arc. These commands generate a closed slot and an open slot with a bump.

```sh
python3 gen-xylemical-svg --seed 8 --slot-prob 100 --bump-prob 0 --slot-snap-type tip --guides
python3 gen-xylemical-svg --seed 11 --slot-type open --slot-prob 100 --bump-prob 100 --guides
```

The default `diameter` mode sets slot depth from a sampled bridge diameter plus the radius of the rounded end. Use `--slot-snap-type tip` to align the tip of that end with the target or `--slot-snap-type corner` to align a corner of the slot’s bounding rectangle.

With `--guides`, orange lines show the circle pairs used for notches, a purple axis shows the slot direction, and green arcs mark a bump. Dashed blue circles show the original sizes of circles that shrank during construction. Use `--unfill --guides` to display only the guides.

## Seeds and batches

With other options present, omitting `--seed` starts at 0 and skips occupied filenames. A fixed seed such as `--seed 42` starts at 42 and increases by one per file. A filename collision adds a numeric suffix to preserve the requested seed.

Use `--seed increment 42` or `--seed decrement 42` to skip occupied filenames in either direction. Without a starting number, these modes start at 1 and −1 respectively. `--seed random` draws a fresh seed for each file.

See the [development guide](DEVELOPMENT.md) for geometry, guide colors, metadata, and tests, or the [changelog](CHANGELOG.md) for version differences.

## License

The source code uses the [MIT License](LICENSE.md). Generated SVGs are dedicated to the public domain under [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/).
