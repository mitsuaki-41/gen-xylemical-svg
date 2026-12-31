"""Command-line front end for reproducible single and batch runs."""

from __future__ import annotations

import argparse
import math
import re
import secrets
import sys
from itertools import count
from pathlib import Path
from typing import Iterator

from .layout import (DEFAULT_BUMP_PERCENT, DEFAULT_SLOT_PERCENT, GRID_TYPES, RADIUS_MAPPINGS, RATIO_TYPES,
                     SLOT_SNAP_TYPES, SLOT_TYPES, SNAP_TYPES, Grid, generate)
from .render_svg import render_svg


def _grid(value: str) -> tuple[int, int]:
    if not re.fullmatch(r"[0-9]+[xX][0-9]+", value):
        raise argparse.ArgumentTypeError("Expected COLSxROWS")
    cols, rows = map(int, value.lower().split("x"))
    if min(cols, rows) < 2:
        raise argparse.ArgumentTypeError("Grid dimensions must both be at least 2")
    return cols, rows


def _ratio_array(value: str) -> tuple[int, ...]:
    parts = value.split()
    if not all(re.fullmatch(r"[0-9]+", part) for part in parts):
        raise argparse.ArgumentTypeError("Expected space-separated nonnegative integers")
    return tuple(map(int, parts))


def _percentage(value: str) -> float:
    try:
        percent = float(value)
    except ValueError:
        raise argparse.ArgumentTypeError("Enter a number from 0 to 100 without a percent sign") from None
    if not 0 <= percent <= 100:
        raise argparse.ArgumentTypeError("Expected a percentage from 0 to 100")
    return percent


def parser() -> argparse.ArgumentParser:
    cli = argparse.ArgumentParser(prog="gen-xylemical-svg", allow_abbrev=False,
                                  description="Generate a closed glyph of circular arcs and tangents.",
                                  epilog="Enter percentages as numbers without a percent sign.",
                                  formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    cli.add_argument("--seed", nargs="+", metavar="MODE_OR_INT", default=argparse.SUPPRESS,
                     help="INT, increment [INT], decrement [INT], or random. Defaults to increment from 0")
    cli.add_argument("--grid-size", metavar="COLSxROWS", type=_grid,
                     default=f"{Grid.cols}x{Grid.rows}", help="Grid size")
    cli.add_argument("--grid-type", choices=GRID_TYPES, default=Grid.kind,
                     help="Lattice geometry")
    cli.add_argument("--r-type", choices=("area-equivalence", "grid-perfect"),
                     default=Grid.r_type, help="Base radius formula")
    cli.add_argument("--r-ratio-type", "--ratio-type", choices=RATIO_TYPES, default=Grid.r_ratio_type,
                     help="Radius series. Chromatic uses 12 equally spaced logarithmic steps")
    cli.add_argument("--r-mapping", choices=RADIUS_MAPPINGS, default=Grid.r_mapping,
                     help="Map any series directly or inversely to radii, keeping the same range")
    cli.add_argument("--chromatic-cycle-ratio", type=float, default=argparse.SUPPRESS, metavar="FACTOR",
                     help="Chromatic only. Frequency multiplier over 12 steps. Use a number "
                          f"above 1, such as 2 for an octave (default: {Grid.r_cycle_ratio:g})")
    cli.add_argument("--r-ratio-array", type=_ratio_array, metavar='"INDICES"',
                     default=" ".join(map(str, Grid.r_ratio_array)),
                     help="Six increasing indices from 0 to 11 in one quoted string. "
                          "Chromatic treats these as pitches in a hexatonic scale")
    cli.add_argument("--snap-type", choices=SNAP_TYPES, default=Grid.snap_type,
                     help="First-stage grid anchor. edge mixes both axes, horizontal-edge uses left/right, "
                          "vertical-edge uses top/bottom")
    cli.add_argument("--slot-type", choices=SLOT_TYPES, default=Grid.slot_type,
                     help="Enclosed cutout, open channel tangent to the next peg, or seeded choice")
    cli.add_argument("--slot-snap-type", choices=SLOT_SNAP_TYPES, default=Grid.slot_snap_type,
                     help="Align the slot tip or a bounding box corner, or set depth "
                          "from a sampled bridge diameter")
    cli.add_argument("--grid-step", type=float, default=18, help="Neighbor spacing")
    cli.add_argument("--r-max-percent", "--max-r-percent", dest="max_r_percent",
                     type=_percentage, default=Grid.max_r_percent, metavar="PERCENT",
                     help="Target largest radius as a percentage of the shorter grid span, before scaling")
    cli.add_argument("--r-scale", type=float, default=1.0,
                     help="Scale all radii after selecting the six levels")
    cli.add_argument("--density", type=float, default=15, help="Percentage of grid points sampled for initial circles")
    cli.add_argument("--margin", type=float, default=18, help="Padding on every side")
    cli.add_argument("--cross-prob", type=_percentage, default=62, metavar="PERCENT",
                     help="Stage-two snap chance per first-stage pair, 0 to 100")
    cli.add_argument("--slot-prob", type=_percentage, default=DEFAULT_SLOT_PERCENT, metavar="PERCENT",
                     help="Chance of trying a slot when eligible, 0 to 100")
    cli.add_argument("--bump-prob", type=_percentage, default=DEFAULT_BUMP_PERCENT, metavar="PERCENT",
                     help="Chance of trying a bump when eligible, 0 to 100")
    cli.add_argument("--rotation-direction", choices=("ccw", "cw"), default="ccw",
                     help="Initial construction and outer path direction (ccw counterclockwise, cw clockwise)")
    cli.add_argument("--stroke", action="store_true", help="Draw outlines")
    cli.add_argument("--unfill", action="store_true", help="Remove the glyph fill")
    cli.add_argument("--no-background", action="store_true", help="Omit the white background for transparent output")
    cli.add_argument("--stroke-width", type=float, default=1.8, help="Outline width in SVG units")
    cli.add_argument("--guides", action="store_true",
                     help="Include construction guides, original circles and their snap points")
    cli.add_argument("--count", type=int, default=1, help="Number of new SVG files")
    cli.add_argument("-o", "--out", type=Path, default=Path("output"), help="SVG file or directory")
    return cli


def seed_sequence(values: list[str] | None) -> tuple[Iterator[int], bool]:
    """Return the seed stream and whether occupied filenames advance it."""
    if not values:
        return count(0), True
    if values == ["random"]:
        return iter(lambda: secrets.randbits(63), None), True
    if len(values) == 1 and values[0] not in ("increment", "decrement"):
        return count(int(values[0])), False
    if len(values) == 2 and values[1] in ("increment", "decrement"):
        values = values[::-1]
    if len(values) > 2 or values[0] not in ("increment", "decrement"):
        raise ValueError("Expected --seed INT, increment [INT], decrement [INT] or random")
    step = 1 if values[0] == "increment" else -1
    start = int(values[1]) if len(values) == 2 else step
    return count(start, step), True


def output_path(out: Path, seed: int, count: int) -> Path:
    if out.is_dir() or (not out.exists() and out.suffix.lower() != ".svg"):
        return out / f"xylemical-{seed}.svg"
    if out.suffix.lower() != ".svg":
        raise ValueError("An existing output file must have the .svg extension")
    return out if count == 1 else out.with_name(f"{out.stem}-{seed}{out.suffix}")


def write_new(dest: Path, svg: str, advance: bool) -> Path | None:
    """Use exclusive creation even if another process writes between checks."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    for index in count():
        path = dest if index == 0 else dest.with_name(f"{dest.stem}-{index}{dest.suffix}")
        try:
            with path.open("x", encoding="utf-8") as output:
                output.write(svg)
            return path
        except FileExistsError:
            if advance:
                return None


def main(argv: list[str] | None = None) -> int:
    cli = parser()
    args = sys.argv[1:] if argv is None else argv
    if not args:
        cli.print_help()
        return 0
    opts = cli.parse_args(args)
    if opts.r_ratio_type != "chromatic" and hasattr(opts, "chromatic_cycle_ratio"):
        cli.error("--chromatic-cycle-ratio requires --r-ratio-type chromatic")
    for key in ("grid_step", "r_scale", "margin", "density", "stroke_width"):
        value = getattr(opts, key)
        if not math.isfinite(value) or value < 0:
            cli.error(f"--{key.replace('_', '-')} must be finite and nonnegative")
    if not opts.grid_step or not opts.r_scale:
        cli.error("--grid-step and --r-scale must be positive")
    if not 0 < opts.density <= 100 or opts.count < 1:
        cli.error("Expected 0 < density <= 100 and count >= 1")
    try:
        grid = Grid(*opts.grid_size, opts.grid_step, opts.grid_type, opts.r_scale,
                    r_type=opts.r_type, r_ratio_type=opts.r_ratio_type, snap_type=opts.snap_type,
                    slot_snap_type=opts.slot_snap_type, slot_type=opts.slot_type,
                    max_r_percent=opts.max_r_percent, r_ratio_array=opts.r_ratio_array,
                    r_cycle_ratio=getattr(opts, "chromatic_cycle_ratio", Grid.r_cycle_ratio),
                    r_mapping=opts.r_mapping)
        seeds, advance = seed_sequence(getattr(opts, "seed", None))
        # A literal single filename never varies with the seed. Suffix it on collision.
        if opts.count == 1 and opts.out.suffix.lower() == ".svg" and not opts.out.is_dir():
            advance = False
        written = 0
        for seed in seeds:
            dest = output_path(opts.out, seed, opts.count)
            if advance and dest.exists():
                continue
            layout = generate(grid, opts.density, opts.cross_prob / 100, seed,
                              rotation_direction=opts.rotation_direction,
                              slot_prob=opts.slot_prob / 100, bump_prob=opts.bump_prob / 100)
            svg = render_svg(layout, seed, opts.margin, stroke=opts.stroke, fill=not opts.unfill,
                             stroke_width=opts.stroke_width, guides=opts.guides,
                             background=not opts.no_background)
            path = write_new(dest, svg, advance)
            if path is not None:
                print(path)
                written += 1
                if written == opts.count:
                    break
    except (ValueError, OSError, OverflowError) as exc:
        cli.error(str(exc))
    return 0
