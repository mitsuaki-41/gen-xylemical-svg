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
| `--r-ratio-type` | `golden` | Choose `golden`, `supergolden`, `primary-golden`, `primary-supergolden`, `natural`, or `prime`. |
| `--r-ratio-array` | `"0 1 3 5 7 10"` | Inspired by a hexatonic scale, six indices set the spacing of the radii. Quote the list of strictly increasing, nonnegative integers. |
| `--r-divisor` | `chromatic` | Choose how the four exponential series space the radii. See the five modes below. |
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

The `--r-divisor` option sets D for the four exponential series. It leaves `natural` and `prime` unchanged. The default indices `0 1 3 5 7 10` have five gaps of 1, 2, 2, 2 and 3. Closing the cycle at 12 adds a sixth gap of 2.

| Mode | Calculation | D for the default indices |
| --- | --- | ---: |
| `chromatic` (default) | Divide the 12 steps of a chromatic cycle by six intervals, including the closing gap. | 2 |
| `mean-gap` | Average the five adjacent gaps. | 2 |
| `rms-gap` | Take the root mean square of the five gaps. Larger gaps carry more weight. | 2.0976 |
| `geometric-gap` | Take the fifth root of the product of the five gaps. | 1.8882 |
| `78-over-sum` | Add 1 to each requested index, then divide 78 by the sum of those weights. | 2.4375 |

With `--r-divisor 78-over-sum`, the twelve weights from 1 through 12 sum to 78. The default indices give weights of 1, 2, 4, 6, 8 and 11, so D = 78 / 32. The radius series and `--r-ratio-array` still start at index 0.

`chromatic` always keeps D at 2. For example, `--r-ratio-array "0 1 2 3 4 5"` gives D = 2 with `chromatic` and D = 1 with `mean-gap`. Pass `--r-divisor mean-gap` to reproduce the 0.3.1 default for custom arrays.

For `golden` and `supergolden`, the multiplier at index n is `B ** (n / D)`, with B = 1.272 or 1.2106. With `mean-gap`, changing the gaps redistributes the intermediate sizes while keeping the largest radius `B ** 5` times the smallest. The `primary-` variants use `B ** ((p - 2) / (6 * D))`, where p is the prime at index n, starting with 2 at index 0. Their range varies with the prime gaps.

On the default 13×13 grid, the generator shifts all six indices by 7 for `golden`, giving radii from about 14.77 to 49.19 SVG units. The `--r-max-percent` target guides index selection. If the initial maximum already exceeds the target, the generator keeps the original indices and sizes. Use `--r-scale 0.5` to halve all radii after selection.

The SVG metadata records the requested indices in `ratioArray`, the selected mode in `ratioDivisor`, the target in `maxRPercent`, and the six multipliers in `radiusRatios`. Multiply each by `radiusUnit` to recover the corresponding radius.

Only the bridge of an open slot can use a radius outside the six selected sizes. In `diameter` mode, the bridge radius can come from earlier entries in the series. In `tip` and `corner` modes its diameter equals the gap between the wall and the edge.

## Slots, bumps, and guides

A closed slot cuts a hole in the glyph. An open slot curves toward the next circle on the outline. A bump adds two rounded arcs before a concave arc. These commands generate a closed slot and an open slot with a bump.

```sh
python3 gen-xylemical-svg --seed 0 --slot-prob 100 --bump-prob 0 --slot-snap-type tip --guides
python3 gen-xylemical-svg --seed 1 --slot-type open --slot-prob 100 --bump-prob 100 --guides
```

The default `diameter` mode sets slot depth from a sampled bridge diameter plus the radius of the rounded end. Use `--slot-snap-type tip` to align the tip of that end with the target or `--slot-snap-type corner` to align a corner of the slot’s bounding rectangle.

With `--guides`, orange lines show the circle pairs used for notches, a purple axis shows the slot direction, and green arcs mark a bump. Dashed blue circles show the original sizes of circles that shrank during construction. Use `--unfill --guides` to display only the guides.

## Seeds and batches

With other options present, omitting `--seed` starts at 0 and skips occupied filenames. A fixed seed such as `--seed 42` starts at 42 and increases by one per file. A filename collision adds a numeric suffix to preserve the requested seed.

Use `--seed increment 42` or `--seed decrement 42` to skip occupied filenames in either direction. Without a starting number, these modes start at 1 and −1 respectively. `--seed random` draws a fresh seed for each file.

See the [development guide](DEVELOPMENT.md) for geometry, guide colors, metadata, and tests, or the [changelog](CHANGELOG.md) for version differences.

## License

The source code uses the [MIT License](LICENSE.md). Generated SVGs are dedicated to the public domain under [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/).
