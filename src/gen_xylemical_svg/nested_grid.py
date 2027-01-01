"""Seeded square and equilateral triangle subdivisions."""

from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property
from math import ceil, sqrt
from random import Random
from typing import Iterator

from .geometry import Line, Vec


@dataclass(frozen=True)
class NestedGrid:
    """Each block is a set of sites sharing one stage-one sampling slot."""

    blocks: tuple[tuple[Vec, ...], ...]
    lines: tuple[Line, ...]

    @cached_property
    def sites(self) -> tuple[Vec, ...]:
        return tuple(site for block in self.blocks for site in block)


def _bands(length: int, rng: Random) -> list[tuple[int, int]]:
    """Return (start, size) pairs, inserting any remainder between whole bands or at an edge."""
    full, remainder = divmod(length, 3)
    sizes = [3] * full
    if remainder:
        sizes.insert(rng.randrange(full + 1), remainder)
    bands = []
    start = 0
    for size in sizes:
        bands.append((start, size))
        start += size
    return bands


def _interior_sites(points: tuple[Vec, ...]) -> tuple[Vec, ...]:
    """Only complete, ungrouped blocks enter here. The fifth site is the 3×3 center."""
    return points[:4] + points[5:] if len(points) == 9 else points


def _square_nest(cols: int, rows: int, seed: int, rng: Random) -> NestedGrid:
    # Keep the subdivision draws independent of both remainder positions.
    col_bands = _bands(cols, Random(f"nest:{seed}:columns"))
    row_bands = _bands(rows, Random(f"nest:{seed}:rows"))
    split_x = next((x for x, width in col_bands if width < 3), None)
    split_y = next((y for y, height in row_bands if height < 3), None)
    blocks = []
    remainders: dict[str, list[Vec]] = {}
    lines = []
    for row, height in row_bands:
        for col, width in col_bands:
            nx, ny = width, height
            if width == height == 3:
                nx = ny = rng.choice((3, 2, 1))
            spacing = width / nx
            left, top = col - .5, row - .5
            xs = [left + (i + .5) * spacing for i in range(nx)]
            ys = [top + (j + .5) * spacing for j in range(ny)]
            points = tuple(Vec(x, y) for x in xs for y in ys)
            if width == height == 3:
                blocks.append(_interior_sites(points))
            else:
                # Merge only the sampling pools. Keep every site and local snap axis.
                if width < 3 and height < 3:
                    region = "center"
                elif width < 3:
                    region = "vertical" if split_y is None else ("top" if row < split_y else "bottom")
                else:
                    region = "horizontal" if split_x is None else ("left" if col < split_x else "right")
                remainders.setdefault(region, []).extend(points)
            right, bottom = min(left + width, cols - 1), min(top + height, rows - 1)
            lines.extend(Line(Vec(x, max(0, top)), Vec(x, bottom)) for x in xs)
            lines.extend(Line(Vec(max(0, left), y), Vec(right, y)) for y in ys)
    blocks.extend(tuple(points) for points in remainders.values())
    return NestedGrid(tuple(blocks), tuple(lines))


# Triangle coordinates are in units of G. Each parent has a horizontal base.
_SIDE = 4.0
_SIN60 = sqrt(3) / 2
_HEIGHT = _SIDE * _SIN60


def _levels(n: int) -> tuple[float, float]:
    """Inset and spacing along the two side directions, centered on the centroid."""
    spacing = 3 / n
    return (_SIDE - (n - 1) * spacing) / 3, spacing


@dataclass(frozen=True)
class _Triangle:
    apex: Vec
    direction: int  # +1 for an upward triangle in SVG coordinates, -1 for downward

    def point(self, a: float, b: float) -> Vec:
        """Walk distances a and b along the left and right sides from the apex."""
        return Vec(self.apex.x + (b - a) / 2,
                   self.apex.y + self.direction * (a + b) * _SIN60)

    def rim_region(self, width: float, height: float) -> str:
        """Group parents sharing a positive-length contact with a frame edge."""
        x, y = self.apex.x, self.apex.y
        base = y + self.direction * _HEIGHT

        def horizontal(edge: float) -> bool:
            half = self.direction * (edge - y) / (2 * _SIN60)
            return 0 < half <= _SIDE / 2 and x + half > 0 and x - half < width

        def vertical(edge: float) -> bool:
            start = y + self.direction * 2 * abs(edge - x) * _SIN60
            lo, hi = sorted((start, base))
            return abs(edge - x) < _SIDE / 2 and max(0, lo) < min(height, hi)

        north, south = horizontal(0), horizontal(height)
        west, east = vertical(0), vertical(width)
        # For narrow frames use the edge nearest the centroid on each axis.
        sides = []
        if north or south:
            cy = (y + 2 * base) / 3
            sides.append("top" if north and (not south or cy <= height / 2) else "bottom")
        if west or east:
            # A thin frame can leave only a mirrored pair spanning both edges.
            nearer_left = x < width / 2 or (x == width / 2 and self.direction == 1)
            sides.append("left" if west and (not east or nearer_left) else "right")
        return "-".join(sides)

    def sites(self, n: int) -> Iterator[tuple[int, int, Vec]]:
        """An inset triangular lattice with 6, 3 or 1 sites."""
        inset, spacing = _levels(n)
        for i in range(n):
            for j in range(n - i):
                yield i, j, self.point(inset + i * spacing, inset + j * spacing)

    def axes(self, n: int, visible: list[tuple[int, int, Vec]]) -> Iterator[Line]:
        """Each retained site lies on three axes parallel to the parent sides."""
        inset, spacing = _levels(n)
        for i in sorted({i for i, _, _ in visible}):
            a = inset + i * spacing
            yield Line(self.point(a, 0), self.point(a, _SIDE - a))
        for j in sorted({j for _, j, _ in visible}):
            b = inset + j * spacing
            yield Line(self.point(0, b), self.point(_SIDE - b, b))
        for k in sorted({i + j for i, j, _ in visible}):
            total = 2 * inset + k * spacing
            yield Line(self.point(total, 0), self.point(0, total))


def _parents(width: float, height: float) -> Iterator[_Triangle]:
    """Center the frame on a shared base and alternate orientation in both directions."""
    half_rows = ceil(height / (2 * _HEIGHT))
    half_cols = ceil(width / _SIDE)
    for row in range(-half_rows, half_rows):
        for col in range(-half_cols, half_cols + 1):
            x = width / 2 + col * _SIDE / 2
            up = (row + col) % 2 == 1
            y = height / 2 + (row if up else row + 1) * _HEIGHT
            yield _Triangle(Vec(x, y), 1 if up else -1)


def _clip_axis(axis: Line, width: float, height: float) -> Line | None:
    """Intersect a finite segment with both coordinate intervals of the viewport."""
    p, d = axis.start, axis.end - axis.start
    lo, hi = 0.0, 1.0
    for origin, delta, limit in ((p.x, d.x, width), (p.y, d.y, height)):
        if not delta:
            if not 0 <= origin <= limit:
                return None
            continue
        start, end = sorted((-origin / delta, (limit - origin) / delta))
        lo, hi = max(lo, start), min(hi, end)
    if hi <= lo:
        return None

    def endpoint(t: float) -> Vec:
        q = p + d * t
        return Vec(max(0, min(width, q.x)), max(0, min(height, q.y)))

    return Line(endpoint(lo), endpoint(hi))


def _triangle_nest(width: float, height: float, rng: Random | None) -> NestedGrid:
    blocks = []
    rim: dict[str, list[Vec]] = {}
    lines = []
    for parent in _parents(width, height):
        n = rng.choice((3, 2, 1)) if rng is not None else 3
        visible = [(i, j, p) for i, j, p in parent.sites(n)
                   if 0 <= p.x <= width and 0 <= p.y <= height]
        if not visible:
            continue
        points = tuple(p for _, _, p in visible)
        region = parent.rim_region(width, height)
        if region:
            rim.setdefault(region, []).extend(points)
        else:
            blocks.append(points)
        for axis in parent.axes(n, visible):
            clipped = _clip_axis(axis, width, height)
            if clipped:
                lines.append(clipped)
    blocks.extend(tuple(points) for points in rim.values())
    return NestedGrid(tuple(blocks), tuple(lines))


def build_nest(cols: int, rows: int, pitch: float, step: float,
               triangle: bool, seed: int) -> NestedGrid:
    """Partition the original sites before density sampling, independently of peg fitting."""
    rng = Random(f"nest:{seed}")
    if triangle:
        width, height = (cols - 1) * _SIN60, rows - .5
        nest = _triangle_nest(width, height, rng)
        if len(nest.blocks) < 2:
            # Full resolution may expose another block at the clipping boundary.
            nest = _triangle_nest(width, height, None)
    else:
        nest = _square_nest(cols, rows, seed, rng)

    def scale(p: Vec) -> Vec:
        # Match the exact viewport edge even if the products round differently.
        return Vec(min(p.x * step, (cols - 1) * pitch), p.y * step)

    return NestedGrid(tuple(tuple(map(scale, block)) for block in nest.blocks),
                      tuple(Line(scale(axis.start), scale(axis.end)) for axis in nest.lines))
