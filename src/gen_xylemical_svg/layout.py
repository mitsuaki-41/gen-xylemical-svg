"""Grid-anchored convex bases, tangent notches and interior counters."""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass, replace
from functools import cached_property
from itertools import combinations, count, product, takewhile
from math import acos, atan2, floor, frexp, isfinite, isqrt, ldexp, log, pi, sqrt, tan, tau, ulp
from random import Random
from typing import Iterator

from .geometry import (CCW, CW, EPS, Arc, Circle, InvalidPath, Line, Segment, Vec,
                       angle, axial_contacts, build_ring, common_tangent, contains_point,
                       direction_entropy, intersects, separated,
                       strictly_encloses)
from .nested_grid import NestedGrid, build_nest

DEFAULT_MAX_R_PERCENT = 24
DEFAULT_RATIO_ARRAY = (0, 1, 3, 5, 7, 10)
GRID_TYPES = ("square", "triangle")
GRID_MODES = ("regular", "nest")
CENTER_LINE_MODES = ("all", "radial", "radial-max")
CYCLE_STEPS = 12
DEFAULT_CYCLE_RATIO = 4.0
RADIUS_MAPPINGS = ("direct", "inverse")
DEFAULT_MAPPING = "direct"
_BASES = {"golden": 1.272, "supergolden": 1.2106}
_PRIMARY = {f"primary-{name}": base for name, base in _BASES.items()}
RATIO_TYPES = ("chromatic", *_BASES, *_PRIMARY, "natural", "prime")


def _primes() -> Iterator[int]:
    yield 2
    yield 3
    for k in count(6, 6):
        for n in (k - 1, k + 1):
            # 2と3の倍数は除外済みなので、5から6刻みで割れば十分
            if all(
                n % d and n % (d + 2) for d in range(5, isqrt(n) + 1, 6)
            ):
                yield n


def _check_cycle_ratio(kind: str, ratio: float) -> None:
    if not isfinite(ratio) or ratio <= 1:
        raise ValueError("--chromatic-cycle-ratio must be finite and greater than 1")
    if kind != "chromatic" and ratio != DEFAULT_CYCLE_RATIO:
        raise ValueError("--chromatic-cycle-ratio requires --r-ratio-type chromatic")


def _chromatic_ratio(index: int, ratio: float) -> float:
    # Preserve exact doublings for the strict slot bridge diameter comparison.
    mantissa, exponent = frexp(ratio)
    if mantissa == .5:
        octaves, step = divmod(index * (exponent - 1), CYCLE_STEPS)
        return ldexp(2 ** (step / CYCLE_STEPS), octaves)
    return ratio ** (index / CYCLE_STEPS)


def _ratio_series(kind: str, cycle_ratio: float = DEFAULT_CYCLE_RATIO) -> Iterator[float]:
    _check_cycle_ratio(kind, cycle_ratio)
    if kind == "chromatic":
        yield from (_chromatic_ratio(index, cycle_ratio) for index in count())
    elif kind == "natural":
        yield from count(1)
    elif kind == "prime":
        yield from _primes()
    elif kind in _PRIMARY:
        base = _PRIMARY[kind]
        yield from (base ** ((p - 2) / 12) for p in _primes())
    else:
        base = _BASES[kind]
        yield from (base ** (n / 2) for n in count())


def _check_indices(indices: tuple[int, ...]) -> None:
    if (len(indices) != 6 or any(type(i) is not int or not 0 <= i < CYCLE_STEPS for i in indices)
            or any(a >= b for a, b in zip(indices, indices[1:]))):
        raise ValueError("--r-ratio-array requires six strictly increasing integers from 0 to 11")


def ratio_set(kind: str, span: float, max_r_percent: float = DEFAULT_MAX_R_PERCENT,
              indices: tuple[int, ...] = DEFAULT_RATIO_ARRAY,
              cycle_ratio: float = DEFAULT_CYCLE_RATIO,
              mapping: str = DEFAULT_MAPPING) -> tuple[float, ...]:
    """Select six ascending radius multipliers with the largest near the target."""
    _check_indices(indices)
    if mapping not in RADIUS_MAPPINGS:
        raise ValueError("Unknown radius mapping")
    target = span * (max_r_percent / 100)
    # For geometric progressions, reflecting indices evaluates min * max / value
    # in the exponent and preserves exact doublings for bridge comparisons.
    geometric = kind == "chromatic" or kind in _BASES
    if mapping == "inverse" and geometric:
        indices = tuple(indices[0] + indices[-1] - i for i in reversed(indices))
    if kind == "chromatic":
        _check_cycle_ratio(kind, cycle_ratio)
        # Both mappings use the same maximum radius and span.
        peak = indices[-1]
        if target > _chromatic_ratio(peak, cycle_ratio):
            lower = floor(CYCLE_STEPS * log(target) / log(cycle_ratio))
            peak = min((lower, lower + 1), key=lambda i: abs(_chromatic_ratio(i, cycle_ratio) - target))
        shift = peak - indices[-1]
        values = tuple(_chromatic_ratio(shift + pitch, cycle_ratio) for pitch in indices)
        if any(a >= b for a, b in zip(values, values[1:])):
            raise ValueError("--chromatic-cycle-ratio is too close to 1 for distinct radii")
        return values
    levels: deque[float] = deque(maxlen=indices[-1] + 1)
    for value in _ratio_series(kind, cycle_ratio):
        if len(levels) == levels.maxlen and abs(value - target) >= abs(levels[-1] - target):
            break
        levels.append(value)
    values = tuple(levels[i] for i in indices)
    if mapping == "inverse" and not geometric:
        # Keep the endpoints exact so the bridge series starts at the same level.
        low, high = values[0], values[-1]
        middle = tuple(low * high / value for value in reversed(values[1:-1]))
        return (low, *middle, high)
    return values


CARDINALS = (Vec(0, -1), Vec(0, 1), Vec(-1, 0), Vec(1, 0))
HORIZONTAL_PAIRS = ("either", "top", "bottom", "both")
SNAP_TYPES = ("center", "edge", "horizontal-edge", "vertical-edge")
SUPPLEMENT_SNAP_TYPES = ("tangent", "center-line")
SLOT_SNAP_TYPES = ("tip", "corner", "diameter")
SLOT_TYPES = ("closed", "open", "random")
OPEN_SLOT_PEG_COUNT = 3
DEFAULT_SLOT_PERCENT = 38
DEFAULT_BUMP_PERCENT = 100


@dataclass(frozen=True)
class Grid:
    cols: int = 13
    rows: int = 13
    step: float = 18
    kind: str = "square"
    multiplier: float = 1
    r_type: str = "grid-perfect"
    r_ratio_type: str = "chromatic"
    snap_type: str = "center"
    slot_snap_type: str = "diameter"
    slot_type: str = "closed"
    max_r_percent: float = DEFAULT_MAX_R_PERCENT
    r_ratio_array: tuple[int, ...] = DEFAULT_RATIO_ARRAY
    r_cycle_ratio: float = DEFAULT_CYCLE_RATIO
    r_mapping: str = DEFAULT_MAPPING
    mode: str = "regular"
    nest_seed: int = 0
    horizontal_pair: str | None = None
    pair_min_percent: float = 38
    axial_tangents: bool = False
    center_line_mode: str = "radial-max"
    supplement_snap_type: str = "tangent"

    def __post_init__(self):
        _check_indices(self.r_ratio_array)
        _check_cycle_ratio(self.r_ratio_type, self.r_cycle_ratio)
        if self.r_mapping not in RADIUS_MAPPINGS:
            raise ValueError("Unknown radius mapping")
        if self.kind not in GRID_TYPES or min(self.cols, self.rows) < 2:
            raise ValueError("Expected a square or triangular grid of at least 2x2")
        if self.mode not in GRID_MODES:
            raise ValueError("Unknown grid mode")
        if self.center_line_mode not in CENTER_LINE_MODES:
            raise ValueError("Unknown center line mode")
        if self.supplement_snap_type not in SUPPLEMENT_SNAP_TYPES:
            raise ValueError("Unknown supplement snap type")
        if self.r_type not in ("area-equivalence", "grid-perfect") or self.r_ratio_type not in RATIO_TYPES:
            raise ValueError("Unknown radius type or ratio series")
        if self.horizontal_pair is not None and self.horizontal_pair not in HORIZONTAL_PAIRS:
            raise ValueError("Unknown horizontal pair mode")
        if not 0 <= self.pair_min_percent <= 100:
            raise ValueError("--pair-min-percent must be between 0 and 100")
        if self.snap_type not in SNAP_TYPES:
            raise ValueError("Unknown grid snap type")
        if self.slot_snap_type not in SLOT_SNAP_TYPES:
            raise ValueError("Unknown slot snap type")
        if not 0 < self.max_r_percent <= 100:
            raise ValueError("--r-max-percent must be greater than 0 and at most 100")
        if self.slot_type not in SLOT_TYPES:
            raise ValueError("Unknown slot type")
        if not (0 < self.step < float("inf") and 0 < self.radius < float("inf")):
            raise ValueError("Grid spacing and base radius must be positive and finite")

    @property
    def pitch(self) -> float:
        return self.step * (sqrt(3) / 2 if self.kind == "triangle" else 1)

    @cached_property
    def min_pair_distance(self) -> float:
        """Use the full frame width, independent of nested sites and SVG margins."""
        return (self.cols - 1) * self.pitch * (self.pair_min_percent / 100)

    @property
    def _radius_factor(self) -> float:
        if self.r_type == "area-equivalence":
            return 0.2625 if self.kind == "triangle" else 0.3536
        return sqrt(3) / 6 if self.kind == "triangle" else 1 / sqrt(2) / 2

    @property
    def radius(self) -> float:
        return self.step * self._radius_factor * self.multiplier

    @cached_property
    def ratios(self) -> tuple[float, ...]:
        pitch = sqrt(3) / 2 if self.kind == "triangle" else 1
        short_side = min((self.cols - 1) * pitch, self.rows - 1)
        return ratio_set(self.r_ratio_type, short_side / self._radius_factor,
                         self.max_r_percent, self.r_ratio_array, self.r_cycle_ratio, self.r_mapping)

    @cached_property
    def radii(self) -> tuple[float, ...]:
        return tuple(self.radius * k for k in self.ratios)

    @property
    def foundation_radii(self) -> tuple[float, ...]:
        """Levels 2–6 apply to initial circles even after turn corrections."""
        return self.radii[1:]

    @cached_property
    def bridge_radii(self) -> tuple[float, ...]:
        """Include smaller series entries for the bridge in diameter mode."""
        series = _ratio_series(self.r_ratio_type, self.r_cycle_ratio)
        smaller = takewhile(lambda k: k < self.ratios[0], series)
        return tuple(self.radius * k for k in smaller) + self.radii

    @property
    def snap_offsets(self) -> tuple[Vec, ...]:
        return {"center": (Vec(0, 0),), "horizontal-edge": CARDINALS[2:],
                "vertical-edge": CARDINALS[:2]}.get(self.snap_type, CARDINALS)

    def place(self, anchor: Vec, radius: float, extremum: Vec) -> Circle:
        if self.snap_type == "center":
            return Circle(anchor, radius)
        # Preserve an eligible extremum. Otherwise choose the side facing
        # the nearer grid boundary along the requested radius axis.
        if self.snap_type == "horizontal-edge" and extremum.x == 0:
            mid_x = (self.cols - 1) * self.pitch / 2
            extremum = Vec(-1 if anchor.x <= mid_x else 1, 0)
        elif self.snap_type == "vertical-edge" and extremum.y == 0:
            mid_y = (self.rows - 1 + (0.5 if self.kind == "triangle" else 0)) * self.step / 2
            extremum = Vec(0, -1 if anchor.y <= mid_y else 1)
        return snap(anchor, radius, extremum)

    def point(self, i: int, j: int) -> Vec:
        shift = (i % 2) / 2 if self.kind == "triangle" else 0
        return Vec(i * self.pitch, (j + shift) * self.step)

    @cached_property
    def nest(self) -> NestedGrid | None:
        if self.mode == "nest":
            return build_nest(self.cols, self.rows, self.pitch, self.step,
                              self.kind == "triangle", self.nest_seed)
        return None

    def lines(self) -> Iterator[Line]:
        if self.nest is not None:
            yield from self.nest.lines
            return
        for i in range(self.cols):
            yield Line(self.point(i, 0), self.point(i, self.rows - 1))
        if self.kind == "square":
            for j in range(self.rows):
                yield Line(self.point(0, j), self.point(self.cols - 1, j))
            return

        # Each diagonal is continuous between its first and last grid points.
        # With the half-step shift of odd columns, the row at column i is
        # k + floor(i/2) or k - ceil(i/2). Clip to 0 <= row < rows.
        last = self.cols - 1
        for k in range(-(last // 2), self.rows):
            lo = max(0, -2 * k)
            hi = min(last, 2 * (self.rows - k) - 1)
            if lo < hi:
                yield Line(self.point(lo, k + lo // 2), self.point(hi, k + hi // 2))
        for k in range(1, self.rows + self.cols // 2):
            lo = max(0, 2 * (k - self.rows) + 1)
            hi = min(last, 2 * k)
            if lo < hi:
                yield Line(self.point(lo, k - (lo + 1) // 2), self.point(hi, k - (hi + 1) // 2))

    def crossings(self, start: Vec, end: Vec) -> list[float]:
        """Ordered fractions where the open center segment crosses a grid line."""
        axis = end - start
        tolerance = EPS * axis.length()
        hits = []
        for line in self.lines():
            edge = line.end - line.start
            det = axis.cross(edge)
            # On a coincident grid line only crossings with other axes count.
            if abs(det) <= tolerance * edge.length():
                continue
            offset = line.start - start
            t = offset.cross(edge) / det
            u = offset.cross(axis) / det
            if EPS < t < 1 - EPS and -EPS <= u <= 1 + EPS:
                hits.append(t)
        # A grid vertex may be shared by several guide segments.
        unique = []
        for t in sorted(hits):
            if not unique or t - unique[-1] > EPS:
                unique.append(t)
        return unique


# Public defaults for callers inspecting the series. Each layout uses its own grid.
RATIO_SETS = {kind: Grid(r_ratio_type=kind).ratios for kind in RATIO_TYPES}
RATIOS = RATIO_SETS[Grid.r_ratio_type]


def snap(anchor: Vec, radius: float, extremum: Vec) -> Circle:
    if extremum not in CARDINALS:
        raise ValueError("Only axial extrema can snap to the grid")
    return Circle(anchor - extremum * radius, radius)


@dataclass(frozen=True)
class LineSnap:
    # Indices refer to the cyclic order, including across the closing seam.
    start: int
    end: int
    target: int
    point: Vec
    axial: bool = False
    alignment: int | None = None  # Equal-radius neighbor D of the concave arc.
    alignment_anchor: Vec | None = None


@dataclass(frozen=True)
class Extension:
    kind: str
    first: int  # Added shoulder E, tip D, then the existing snap C.

    @property
    def snap(self) -> int:
        return self.first + 2


@dataclass(frozen=True)
class SlotAnchor:
    anchors: tuple[int, int]  # Outer tangent runs from peg i to peg j.
    radius_source: int
    perpendicular: Line  # Outer tangent endpoint to the snapped corner or slot tip.
    tip: Vec  # Apex of the semicircle at the snapped end.
    contact: Vec  # Where the nearer straight side meets that semicircle.
    bridge_radius: float  # Half the gap between the outer edge and the near wall.


@dataclass(frozen=True)
class Cutout(SlotAnchor):
    pegs: tuple[Circle, Circle]
    path: list[Segment]

    @property
    def axis(self) -> Line:
        return Line(self.pegs[0].center, self.pegs[1].center)


@dataclass(frozen=True)
class OpenSlot(SlotAnchor):
    first: int  # Bridge, cap, bend, or the reverse order.
    mouth: Line  # Removed portion of the original outer tangent.
    reference: Line
    axis: Line  # From the cap center to the second center of the equivalent closed slot.
    inner_bend: int  # Single semicircular bridge between the parallel tangents.
    outer_bend: int  # The corner leading directly to the next original peg.
    cap: int

    @property
    def target(self) -> int:
        return self.anchors[1] if self.outer_bend != self.first else self.anchors[0]

    @property
    def indices(self) -> range:
        return range(self.first, self.first + OPEN_SLOT_PEG_COUNT)


@dataclass
class Layout:
    grid: Grid
    pegs: list[Circle]
    path: list[Segment]
    line_snaps: tuple[LineSnap, ...] = ()
    supplements: tuple[int, ...] = ()
    extension: Extension | None = None
    cutout: Cutout | None = None
    # Stable foundation order, even when insertions shift the active peg indices.
    grid_snaps: tuple[tuple[Circle, Vec], ...] = ()
    open_slot: OpenSlot | None = None
    candidate_count: int = 0
    # Directed stage-one supports stay identifiable when insertions shift peg indices.
    paired_tangents: tuple[Line, ...] = ()
    supplement_targets: tuple[int, ...] = ()  # Distance reference for each E, either B or C.

    @property
    def resized_pegs(self) -> list[tuple[int, Circle, Vec]]:
        return [(i, original, anchor)
                for i, (original, anchor) in zip(self.foundation, self.grid_snaps)
                if self.pegs[i].radius < original.radius]

    @property
    def foundation(self) -> list[int]:
        """Indices of the original grid pegs, in cyclic order."""
        excluded = {ref.target for ref in self.line_snaps}
        excluded.update(ref.alignment for ref in self.line_snaps if ref.alignment is not None)
        excluded.update(self.supplements)
        if self.extension:
            excluded.update(range(self.extension.first, self.extension.snap))
        if self.open_slot:
            excluded.update(self.open_slot.indices)
        return [i for i in range(len(self.pegs)) if i not in excluded]

    def arc_index(self, i: int) -> int:
        """Peg zero closes the path. The E–D contact omits one straight segment."""
        i %= len(self.pegs)
        if i == 0:
            return len(self.path) - 1
        return 2 * i - 1 - int(self.extension is not None and i > self.extension.first)

    def arc(self, i: int) -> Arc:
        segment = self.path[self.arc_index(i)]
        assert isinstance(segment, Arc)
        return segment

    def edge(self, i: int) -> Line:
        """Outgoing straight tangent at peg i, except at the direct E–D join."""
        segment = self.path[(self.arc_index(i) + 1) % len(self.path)]
        if not isinstance(segment, Line):
            raise InvalidPath("No straight tangent at a direct arc contact")
        return segment

    @property
    def turns(self) -> list[int]:
        return [self.arc(i).turn for i in range(len(self.pegs))]

    @property
    def outer_turn(self) -> int:
        # SVG's y axis points down. Concave arcs contribute the opposite sign.
        winding = sum(arc.turn * arc.span for arc in self.path if isinstance(arc, Arc))
        return CW if winding > 0 else CCW

    @property
    def line_snap(self) -> LineSnap | None:
        """First contact for clients using the single-snap API."""
        return self.line_snaps[0] if self.line_snaps else None

    @property
    def construction(self) -> Line | None:
        ref = self.line_snap
        return Line(self.pegs[ref.start].center, self.pegs[ref.end].center) if ref else None


def _sample_sites(grid: Grid, count: int, rng: Random) -> list[Vec]:
    """Sample without replacement, giving each nonempty nest one draw at most."""
    if grid.nest is not None:
        blocks = grid.nest.blocks
        if len(blocks) < 2:
            raise ValueError("--grid-mode nest requires at least two nonempty blocks. Increase --grid-size")
        return [rng.choice(block) for block in rng.sample(blocks, min(count, len(blocks)))]
    indices = rng.sample(range(grid.cols * grid.rows), count)
    return [grid.point(index % grid.cols, index // grid.cols) for index in indices]


def _exposed_indices(circles: list[Circle], outer: int) -> list[int]:
    """Walk the supporting tangents of the disks in traversal order."""
    # Start with the vertical support on the right. At a tie take the last
    # contact in the direction of travel, skipping any zero-length arcs.
    first = max(range(len(circles)), key=lambda i: (
        circles[i].center.x + circles[i].radius, outer * circles[i].center.y))
    order = [first]
    phase = 0.0
    while True:
        a = circles[order[-1]]
        best, length, successor = tau, 0.0, None
        for i, b in enumerate(circles):
            delta = b.center - a.center
            distance = delta.length()
            dr = a.radius - b.radius
            if distance <= abs(dr) + EPS * max(a.radius, b.radius):
                continue
            # The outward normal satisfies dot(normal, delta) = dr.
            # Its first forward rotation gives the next supporting tangent.
            angle = (outer * atan2(delta.y, delta.x) - acos(dr / distance)) % tau
            if angle <= phase + EPS or angle >= tau - EPS:
                continue
            chord = distance * distance - dr * dr
            if angle < best - EPS or (abs(angle - best) <= EPS and chord > length):
                best, length, successor = angle, chord, i
        if successor is None or successor == first:
            return order
        if successor in order:
            # A disk with disjoint exposed arcs would use the same peg twice.
            return []
        order.append(successor)
        phase = best


def _pair_rows(grid: Grid, anchor: Vec) -> Iterator[list[Vec]]:
    """Try the support circle's row first, then nearby rows if it has no partner."""
    if grid.nest is None:
        stride = 2 if grid.kind == "triangle" else 1
        if grid.cols <= stride:
            return
        row = round(anchor.y / grid.step * stride)
        # Odd and even columns occupy separate rows on triangular grids.
        for distance in range(grid.rows * stride):
            for level in ((row,) if distance == 0 else (row - distance, row + distance)):
                j, shift = divmod(level, stride)
                if 0 <= j < grid.rows:
                    yield [grid.point(i, j) for i in range(shift, grid.cols, stride)]
        return

    rows: dict[float, list[Vec]] = {}
    for point in grid.nest.sites:
        # Mirrored triangles can differ by a few ulps on a shared row.
        rows.setdefault(round(point.y / grid.step, 10), []).append(point)
    for y in sorted(rows, key=lambda y: abs(y - anchor.y / grid.step)):
        yield rows[y]


def _pair_spacing_ok(grid: Grid, a: Vec, b: Vec, extra: float = 0) -> bool:
    """Allow only coordinate roundoff at the requested center spacing."""
    minimum = grid.min_pair_distance
    tolerance = 8 * ulp(max(abs(a.x), abs(b.x), minimum))
    return abs(a.x - b.x) + extra >= minimum - tolerance


def _align_pairs(grid: Grid, sites: list[Vec], circles: list[Circle], extrema: list[Vec],
                 sides: tuple[int, ...], rng: Random) -> bool:
    """Correct a trial in place. A side of -1 means top in SVG coordinates."""
    blocks = {p: i for i, block in enumerate(grid.nest.blocks) for p in block} if grid.nest else {}

    def group(point: Vec) -> int | Vec:
        return blocks.get(point, point)

    def choose_pair(free: list[Vec], anchor: Vec, extra: float,
                    sampled: set[Vec]) -> tuple[Vec, Vec] | None:
        if len({group(p) for p in free}) < 2:
            return None
        left = min(free, key=lambda p: p.x)
        right = max(free, key=lambda p: p.x)
        if not _pair_spacing_ok(grid, left, right, extra):
            return None
        for first in sorted(free, key=lambda p: abs(p.x - anchor.x)):
            if not (_pair_spacing_ok(grid, first, left, extra)
                    or _pair_spacing_ok(grid, first, right, extra)):
                continue
            partners = [p for p in free if group(p) != group(first)]
            # Keep the original seeded choice when it already qualifies.
            second = rng.choice([p for p in partners if p in sampled] or partners)
            if _pair_spacing_ok(grid, first, second, extra):
                return first, second
            valid = [p for p in partners if _pair_spacing_ok(grid, first, p, extra)]
            if valid:
                return first, rng.choice([p for p in valid if p in sampled] or valid)
        return None

    reserved: set[int | Vec] = set()
    for side in sides:
        available = [i for i, p in enumerate(sites) if group(p) not in reserved]
        support = max(available, key=lambda i: side * circles[i].center.y + circles[i].radius)
        anchor = sites[support]
        edge = extrema[support]
        owners = {group(sites[i]): i for i in available}
        sampled = set(sites)
        for row in _pair_rows(grid, anchor):
            free = [p for p in row if group(p) not in reserved]
            # Moving inward from a sparse rim uses the largest foundation radius.
            inward = side * (row[0].y - anchor.y) < -EPS * grid.step
            radius = grid.foundation_radii[-1] if inward else circles[support].radius
            # Left/right snaps offset the two centers outward by one radius each.
            extra = 2 * radius if edge.x and grid.snap_type != "center" else 0
            pair = choose_pair(free, anchor, extra, sampled)
            if pair:
                break
        else:
            return False

        # Reuse a selected block's own slot. A new block replaces the nearest
        # unreserved sample, keeping the density budget and other draws intact.
        first, second = pair
        used = {owners[group(p)] for p in pair if group(p) in owners}
        limit = side * grid.place(first, radius, edge).center.y + radius
        for p in pair:
            index = owners.get(group(p))
            if index is None:
                index = min((i for i in available if i not in used),
                            key=lambda i: (i != support, (sites[i] - p).length()))
                used.add(index)
            if edge.x:
                edge = Vec(1 if p.x == min(first.x, second.x) else -1, 0)
            sites[index], extrema[index] = p, edge
            circles[index] = grid.place(p, radius, edge)
            reserved.add(group(p))

        # Moving a pair inward can leave isolated circles beyond its support.
        # Try smaller radii at the original anchor before moving to a free block.
        if inward:
            occupied = {group(p) for p in sites}
            for i in available:
                if i in used or side * circles[i].center.y + circles[i].radius <= limit + EPS * grid.step:
                    continue
                occupied.remove(group(sites[i]))
                free_sites = [p for p in blocks if group(p) not in occupied and p != sites[i]]
                free_sites.sort(key=lambda p: (p - sites[i]).length())
                for p in [sites[i], *free_sites]:
                    choices = (grid.place(p, r, extrema[i]) for r in reversed(grid.foundation_radii)
                               if r <= circles[i].radius)
                    fit = next((c for c in choices if side * c.center.y + c.radius < limit - EPS * grid.step), None)
                    if fit:
                        sites[i], circles[i] = p, fit
                        occupied.add(group(p))
                        break
                else:
                    return False
    return True


def _pair_tangent(base: Layout, side: int) -> Line | None:
    """Find the actual exposed support, including the closing tangent."""
    limit = max(side * c.center.y + c.radius for c in base.pegs)
    tol = EPS * base.grid.step
    for i, a in enumerate(base.pegs):
        b = base.pegs[(i + 1) % len(base.pegs)]
        if a.radius != b.radius or abs(a.center.y - b.center.y) > tol:
            continue
        if not _pair_spacing_ok(base.grid, a.center, b.center):
            continue
        edge = base.edge(i)
        if all(abs(side * p.y - limit) <= tol for p in (edge.start, edge.end)):
            return edge
    return None


def _foundation(grid: Grid, sites: list[Vec], rng: Random, outer: int) -> Layout:
    """Fit the convex first contour, optionally aligning its horizontal supports."""
    if outer == CCW:
        sites.reverse()
    sizes = grid.foundation_radii
    edges = grid.snap_offsets
    mode = grid.horizontal_pair
    sides = {"top": (-1,), "bottom": (1,), "both": (-1, 1)}.get(mode, ())
    if mode == "either":
        sides = (rng.choice((-1, 1)),)
    if mode == "both" and len(sites) < 4:
        raise ValueError("--horizontal-pair both requires four sampled sites in distinct blocks")
    sampled = sites
    attempts = 32 if len(sites) > 2 else 0
    if sides:
        # Mixed edge anchors must also expose all four extrema on the hull.
        attempts = 256 if grid.snap_type == "edge" else 64
    for attempt in range(attempts):
        if sides:
            sites = sampled.copy()
        extrema = rng.choices(edges, k=len(sites))
        candidates = [grid.place(point, rng.choice(sizes), edge)
                      for point, edge in zip(sites, extrema)]
        if sides:
            if attempt and attempt % 32 == 0:
                sides = (-sides[0],) if mode == "either" else sides[::-1]
            if not _align_pairs(grid, sites, candidates, extrema, sides, rng):
                continue
        order = _exposed_indices(candidates, outer)
        if len(order) < min(3, len(sites)) or (mode == "both" and len(order) < 4):
            continue
        if grid.snap_type == "edge" and len({extrema[i] for i in order}) < min(4, len(order)):
            continue
        pegs = [candidates[i] for i in order]
        if not any(peg.radius == pegs[i-1].radius for i, peg in enumerate(pegs)):
            continue
        try:
            path = _checked_ring(grid, pegs, [outer] * len(pegs))
        except InvalidPath:
            continue
        base = Layout(grid, pegs, path, grid_snaps=tuple((candidates[i], sites[i]) for i in order))
        base.paired_tangents = tuple(edge for side in sides
                                     if (edge := _pair_tangent(base, side)) is not None)
        if len(base.paired_tangents) == len(sides) and _valid_returns(base):
            return base

    if mode:
        raise ValueError(f"Could not fit --horizontal-pair {mode} with centers at least "
                         f"{grid.pair_min_percent:g}% of the grid width apart")

    # Even a two-peg fallback must use sampled sites. Keep the centers apart
    # by offsetting each away from the other along its permitted axis.
    start = sites[0]
    end = max(sites, key=lambda point: (point - start).length())
    delta = end - start
    first = Vec(1 if delta.x >= 0 else -1, 0)
    last = Vec(0, -1 if delta.y >= 0 else 1)
    if grid.snap_type == "vertical-edge":
        first = last * -1
    elif grid.snap_type == "horizontal-edge":
        last = first * -1
    r = rng.choice(sizes)
    a = grid.place(start, r, first)
    b = grid.place(end, r, last)
    return Layout(grid, [a, b], build_ring([a, b], [outer, outer]),
                  grid_snaps=((a, start), (b, end)))


def _visible(layout: Layout, relation: LineSnap) -> bool:
    arc = layout.arc(relation.target)
    return arc.contains_angle(relation.point, 0) and min(
        (p - relation.point).length() for p in (arc.start, arc.end)
    ) > 1e-6 * arc.circle.radius


def _checked_ring(grid: Grid, pegs: list[Circle], turns: list[int], *,
                  clearance_scale: float = 1, arc_join: int | None = None) -> list[Segment]:
    path = build_ring(pegs, turns, arc_join=arc_join)
    # Reject chords whose rounded SVG endpoints lose direction at 1e-8 accuracy.
    for arc in path:
        if not isinstance(arc, Arc):
            continue
        scale = max(abs(arc.start.x), abs(arc.start.y), abs(arc.end.x), abs(arc.end.y))
        if (arc.start - arc.end).length() < 2 * ulp(scale) / 1e-8:
            raise InvalidPath("Arc too short to serialize reliably")
    # Parallel outlines reveal hairline gaps that would close up in stroke mode.
    pad = clearance_scale * min(0.4 * grid.step, 0.6 * min(c.radius for c in pegs))
    for offset in (-pad, pad):
        parallel = [Circle(c.center, c.radius + t * offset) for c, t in zip(pegs, turns)]
        build_ring(parallel, turns, arc_join=arc_join)
    return path


def _insert(layout: Layout, after: int, extra: list[Circle], turns: list[int],
            reference: LineSnap | None = None, *, anchor: Circle | None = None,
            clearance_scale: float = 1, bump: bool = False) -> Layout:
    """Rebuild the entire ring and retain only visible, non-intersecting contacts."""
    k = after + 1
    for ref in layout.line_snaps:
        if ref.alignment is not None and {after, k % len(layout.pegs)} & {ref.target, ref.alignment}:
            raise InvalidPath("An insertion would split an aligned notch")
    pegs = layout.pegs[:k] + extra + layout.pegs[k:]
    if anchor is not None:
        pegs[after] = anchor

    def shift(index: int) -> int:
        return index + len(extra) if index >= k else index

    extension = layout.extension
    if bump:
        extension = Extension("bump", k)
    elif extension:
        extension = Extension(extension.kind, shift(extension.first))
    refs = tuple(replace(r, start=shift(r.start), end=shift(r.end), target=shift(r.target),
                         alignment=shift(r.alignment) if r.alignment is not None else None)
                 for r in layout.line_snaps)
    if reference:
        refs += (replace(reference, start=shift(reference.start), end=shift(reference.end), target=k),)
    # A correction can shrink the next circle, and a slot can replace it.
    for ref in refs:
        following = pegs[(ref.target + 1) % len(pegs)]
        if pegs[ref.target].radius >= following.radius:
            raise InvalidPath("A snapped circle must be smaller than its successor")
    original = layout.turns
    path = _checked_ring(layout.grid, pegs, original[:k] + turns + original[k:],
                         clearance_scale=clearance_scale,
                         arc_join=extension.first if extension else None)
    candidate = Layout(layout.grid, pegs, path, refs, tuple(map(shift, layout.supplements)),
                       extension=extension, grid_snaps=layout.grid_snaps,
                       paired_tangents=layout.paired_tangents,
                       supplement_targets=tuple(map(shift, layout.supplement_targets)))
    # An insertion before A can change its approach, even if A–E stays intact.
    for old, k in zip(layout.supplements, candidate.supplements):
        span = candidate.arc(k - 1).span
        if span > pi + EPS:
            raise InvalidPath("A corrected turn would exceed a half-turn")
        if span < pi - EPS and layout.arc(old - 1).span >= pi - EPS:
            raise InvalidPath("A correction would lose its parallel tangents")
    for ref in refs:
        if not _visible(candidate, ref):
            raise InvalidPath("A contact would leave its visible arc")
        if ref.axial and all(direction_entropy(candidate.edge(i)) > 0 for i in (ref.target - 1, ref.target)):
            raise InvalidPath("A notch would lose its axis-aligned tangent")
    return candidate


def _draw_pairs(n: int, prob: float, rng: Random, *, origin: int | None = None) -> list[tuple[int, int]]:
    """Draw once per eligible line before any geometry checks."""
    if origin is None:
        candidates = combinations(range(n), 2)
    else:
        candidates = ((origin, j) for j in range(n) if j != origin)
    pairs = [pair for pair in candidates if rng.random() < prob]
    rng.shuffle(pairs)
    return pairs


def _try_snap(layout: Layout, start: int, end: int, rng: Random) -> Layout:
    """Use the first feasible insertion when fitting the whole contour."""
    return next(_snap_candidates(layout, start, end, rng), layout)


def _notch_options(layout: Layout, start: int, end: int, rng: Random
                   ) -> Iterator[tuple[int, Vec, Line, Arc, Line]]:
    """Generate local contacts in grid order or enumerate the axial solutions."""
    pegs = layout.pegs
    origin = pegs[start].center
    delta = pegs[end].center - origin
    axis = delta.unit()
    outer = layout.outer_turn
    turns = layout.turns
    grid = layout.grid
    edges = [i for i in range(len(pegs))
             if turns[i] == turns[(i + 1) % len(pegs)] == outer
             and layout.edge(i) not in layout.paired_tangents]
    if not edges:
        return
    crossings = []
    if not grid.axial_tangents:
        crossings = grid.crossings(origin, pegs[end].center)
        if not crossings:
            return
        # Try edges parallel to the reference segment first. Shuffle ties.
        rng.shuffle(edges)

        def misalignment(i: int) -> float:
            line = layout.edge(i)
            return abs(axis.cross(line.tangent(line.start)))

        edges.sort(key=misalignment)

    mean = sum(c.radius for c in pegs) / len(pegs)
    for i in edges:
        before, after = pegs[i], pegs[(i + 1) % len(pegs)]
        if after.radius <= grid.radii[0]:
            continue
        sizes = [r for r in grid.radii if .28 * mean <= r <= .85 * mean and r < after.radius]
        sizes = sizes or [grid.radii[0]]
        side = -outer if axis.dot(after.center - before.center) >= 0 else outer
        normal = axis.perp() * side
        if grid.axial_tangents:
            # Probe interior points as well, for coincident constraints and
            # diagonal alternatives if the axis-aligned contacts fail.
            positions = []
            for radius in sizes:
                roots = axial_contacts(origin, delta, normal * radius, radius, before, after)
                positions.extend((radius, t) for t in dict.fromkeys((*roots, .25, .5, .75)))
        else:
            targets = (rng.uniform(.28, .72), .5, .25, .75)
            if outer == CCW:
                targets = tuple(1 - t for t in targets)
            choices = [min(crossings, key=lambda t: abs(t - target)) for target in targets]
            positions = ((rng.choice(sizes), t) for t in dict.fromkeys(choices))
        for radius, t in positions:
            point = origin + delta * t
            peg = Circle(point + normal * radius, radius)
            if not separated(before, peg) or not separated(peg, after):
                continue
            incoming = common_tangent(before, peg, outer, -outer)
            outgoing = common_tangent(peg, after, -outer, outer)
            notch = Arc(incoming.end, outgoing.start, peg, -outer)
            if notch.contains_angle(point, 0):
                yield i, point, incoming, notch, outgoing


def _snap_candidates(layout: Layout, start: int, end: int, rng: Random) -> Iterator[Layout]:
    """Validate each candidate with the same winding, visibility and clearance checks."""
    outer = layout.outer_turn
    options = _notch_options(layout, start, end, rng)
    if layout.grid.axial_tangents:
        ranked = [(sorted((direction_entropy(incoming), direction_entropy(outgoing))),
                   (i, point, incoming, notch, outgoing))
                  for i, point, incoming, notch, outgoing in options]
        rng.shuffle(ranked)
        ranked.sort(key=lambda item: item[0])
        candidates = ((score[0] == 0, option) for score, option in ranked)
    else:
        candidates = ((False, option) for option in options)
    for axial, (i, point, incoming, notch, outgoing) in candidates:
        before_arc, after_arc = layout.arc(i), layout.arc(i + 1)
        # Only these two arcs and the inserted notch change the signed
        # turning angle. Reject extra revolutions before testing intersections.
        left = Arc(before_arc.start, incoming.start, before_arc.circle, outer)
        right = Arc(outgoing.end, after_arc.end, after_arc.circle, outer)
        if abs(left.span + right.span - notch.span - before_arc.span - after_arc.span) > pi:
            continue
        link = layout.edge(i)
        fixed = (s for s in layout.path if s is not before_arc and s is not after_arc and s is not link)
        if any(intersects(part, s, 0) for s in fixed for part in (incoming, outgoing, notch)):
            continue
        try:
            ref = LineSnap(start, end, i + 1, point, axial=axial)
            yield _insert(layout, i, [notch.circle], [-outer], ref)
        except InvalidPath:
            continue


def _second_stage(base: Layout, budget: int, prob: float, rng: Random) -> Layout:
    """Select a single origin before or after sampling, or use all sampled pairs."""
    n = len(base.pegs)
    mode = base.grid.center_line_mode
    origin = rng.randrange(n) if mode == "radial" else None
    pairs = _draw_pairs(n, prob, rng, origin=origin)
    if mode != "radial-max":
        return _fit_pairs(base, budget, pairs, rng)
    if not pairs or n >= budget:
        return base

    # Each sampled pair can radiate from either endpoint.
    rays: dict[int, list[tuple[int, int]]] = {}
    for i, j in pairs:
        rays.setdefault(i, []).append((i, j))
        rays.setdefault(j, []).append((j, i))
    # Keep the previous trial order so the same seed reproduces the
    # earlier placement attempts. Only completed fits count toward the score.
    groups = list(rays.values())
    rng.shuffle(groups)
    groups.sort(key=len, reverse=True)
    best: list[Layout] = []
    maximum = 0
    for group in groups:
        trial = _fit_pairs(base, budget, group, rng)
        count = len(trial.line_snaps)
        if count > maximum:
            maximum = count
            best = [trial]
        elif count == maximum and count:
            best.append(trial)
    if not best:
        return base
    return rng.choice(best) if len(best) > 1 else best[0]


def _fit_pairs(base: Layout, budget: int, pairs: list[tuple[int, int]], rng: Random) -> Layout:
    """Fit one set of center lines without redrawing pairs or changing origins."""
    # Fit the whole contour first. If it fails, replay the same pair draws
    # with alternative positions, admitting only individually repairable steps.
    outline = base
    for incremental in (False, True):
        layout = base
        for i, j in pairs:
            if len(layout.pegs) >= budget:
                break
            indices = layout.foundation
            if not incremental:
                layout = _try_snap(layout, indices[i], indices[j], rng)
                continue
            retry_state = None
            for trial in _snap_candidates(layout, indices[i], indices[j], rng):
                corrected = _fit_returns(trial)
                if corrected is not None:
                    # Keep return corrections out of subsequent snap trials.
                    outline, layout = corrected, trial
                    break
                if retry_state is None:
                    # Diagnose a blocked return on a copy. Never use that
                    # unprotected path as a candidate for the actual outline.
                    if not layout.paired_tangents or _fit_returns(replace(trial, paired_tangents=())) is None:
                        break
                    retry_state = rng.getstate()
            if retry_state is not None:
                # Extra searches must not consume later pairs' random draws.
                rng.setstate(retry_state)
        if not incremental:
            corrected = _fit_returns(layout)
            if corrected is not None:
                return corrected
    return outline


def _valid_returns(layout: Layout) -> bool:
    """Check the completed ring, including peg zero and the closing edge."""
    outer = layout.outer_turn
    for i, peg in enumerate(layout.pegs):
        arc = layout.arc(i)
        if arc.turn != outer or arc.span < pi - EPS or not contains_point(layout.path, peg.center):
            continue
        # The open slot deliberately bridges two parallel sides with one semicircle.
        if layout.open_slot and i == layout.open_slot.inner_bend and arc.span <= pi + EPS:
            continue
        following = layout.arc(i + 1)
        if arc.span > pi + EPS or following.turn != outer or peg.radius != following.circle.radius:
            return False
    return True


def _fit_returns(layout: Layout) -> Layout | None:
    # Only the auxiliary parallel outlines get a narrower clearance on retry.
    # Actual intersections, tangency, and snap visibility are always checked.
    for scale in (1, .5):
        candidate = _supplement(layout, clearance_scale=scale)
        if all(edge in candidate.path for edge in layout.paired_tangents) and _valid_returns(candidate):
            return candidate
    return None


def _supplement(layout: Layout, *, clearance_scale: float = 1) -> Layout:
    """Insert E after A using the selected direction and distance reference."""
    outer = layout.outer_turn
    center_line = layout.grid.supplement_snap_type == "center-line"
    offset = 1 if center_line else 2
    # Use the order before this pass, including across the closing seam.
    # Traversing backwards keeps each remaining A at its original index.
    original = layout.pegs
    for i in reversed(range(len(original))):
        arc = layout.arc(i)
        if arc.turn != outer or arc.span < pi - EPS:
            continue
        if layout.paired_tangents and layout.edge(i) in layout.paired_tangents:
            continue
        a = layout.pegs[i]
        if not contains_point(layout.path, a.center):
            continue
        # A → C → B becomes A → E → C → B. Never shorten AE on a retry.
        target = original[(i + offset) % len(original)]
        delta = target.center - a.center
        spacing = .38 * delta.length()
        if spacing <= EPS * layout.grid.step:
            continue
        smaller = [r for r in layout.grid.foundation_radii if r < a.radius]
        previous = layout.pegs[i - 1]
        previous_turn = layout.turns[i - 1]
        for radius in (a.radius, *reversed(smaller)):
            anchor = Circle(a.center, radius)
            try:
                # Resizing A also changes its incoming tangent.
                line = common_tangent(previous, anchor, previous_turn, outer)
                incoming = line.tangent(line.end)
                # The tangent between equal circles is parallel to AE.
                # When AC would turn too far, retain the distance and reverse.
                on_line = center_line and angle(incoming, delta, outer) <= pi + EPS
                travel = delta * .38 if on_line else incoming * -spacing
                e = Circle(a.center + travel, radius)
                candidate = _insert(layout, i, [e], [outer], anchor=anchor,
                                    clearance_scale=clearance_scale)
            except InvalidPath:
                continue
            span = candidate.arc(i).span
            if (span <= pi + EPS and (on_line or span >= pi - EPS)
                    and candidate.arc(i + 1).span < pi - EPS
                    and all(edge in candidate.path for edge in layout.paired_tangents)):
                candidate.supplements += (i + 1,)
                layout = candidate
                break
    if layout.supplements:
        # Map the original neighbors to their final indices after this pass.
        order = [j for j in range(len(layout.pegs)) if j not in layout.supplements]
        targets = {j: order[(n + offset) % len(order)] for n, j in enumerate(order)}
        layout.supplement_targets = tuple(targets[k - 1] for k in layout.supplements)
    return layout


def _alignment_sites(grid: Grid, origin: Vec, along: Vec, occupied: set[Vec]) -> Iterator[Vec]:
    """Find the row or column of anchors for one choice of snap offset."""
    if grid.nest:
        for block in grid.nest.blocks:
            if occupied.isdisjoint(block):
                yield from block
        return

    # Only one column or staggered row could fit. Check the exact
    # displacement after reconstructing each center with Grid.place.
    if along.y:
        i = round(origin.x / grid.pitch)
        if 0 <= i < grid.cols:
            for j in range(grid.rows):
                yield grid.point(i, j)
    else:
        for i in range(grid.cols):
            j = round((origin.y - grid.point(i, 0).y) / grid.step)
            if 0 <= j < grid.rows:
                yield grid.point(i, j)


def _alignment_candidates(layout: Layout, target: int, side: int) -> Iterator[tuple[Circle, Vec | None]]:
    """Fit D between C and the neighbor on its diagonal side (-1 before, +1 after)."""
    grid = layout.grid
    outer = layout.outer_turn
    c = layout.pegs[target]
    neighbor = layout.pegs[(target + side) % len(layout.pegs)]
    radius = neighbor.radius
    gap = radius + c.radius
    delta = neighbor.center - c.center
    tol = EPS * grid.step
    for tangent in CARDINALS:
        # The opposite turns put C and D on opposite sides of the tangent.
        # The remaining free coordinate is the length of the cross tangent.
        normal = tangent.perp() * outer
        along = tangent * side
        depth, limit = delta.dot(normal), delta.dot(along)
        # D must turn outward by less than a half-turn, and its
        # projection along the new tangent must fall between C and its neighbor.
        if depth <= gap + tol or limit <= tol:
            continue
        origin = c.center + normal * gap
        occupied = {p for _, p in layout.grid_snaps}
        occupied.update(r.alignment_anchor for r in layout.line_snaps if r.alignment_anchor is not None)
        snapped = []
        for extremum in grid.snap_offsets:
            start = origin + extremum * radius
            for point in _alignment_sites(grid, start, along, occupied):
                if point in occupied:
                    continue
                d = grid.place(point, radius, extremum)
                offset = d.center - origin
                run = offset.dot(along)
                if abs(offset.dot(normal)) <= tol and tol < run <= limit + tol:
                    snapped.append((run, d, point))
        # At the far limit D and its equal-radius neighbor have the
        # same projection along the cross tangent, so D turns exactly 90°.
        # Keep the anchor when the right-angle solution is also on the grid.
        snapped.sort(key=lambda item: -item[0])
        if snapped and abs(snapped[0][0] - limit) <= tol:
            _, d, point = snapped.pop(0)
            yield d, point
        else:
            yield Circle(origin + along * limit, radius), None
        for _, d, point in snapped:
            yield d, point
        for run in dict.fromkeys((limit * gap / depth, limit * .75, limit * .5, limit * .25)):
            yield Circle(origin + along * run, radius), None


def _align_notches(layout: Layout, budget: int) -> Layout:
    """Keep C and its contact fixed while making its second tangent axial."""
    outer = layout.outer_turn
    for k in range(len(layout.line_snaps)):
        if len(layout.pegs) >= budget:
            break
        ref = layout.line_snaps[k]
        target = ref.target
        incoming = direction_entropy(layout.edge(target - 1)) == 0
        outgoing = direction_entropy(layout.edge(target)) == 0
        if incoming == outgoing:
            continue
        side = 1 if incoming else -1
        after = target if incoming else target - 1
        if after in layout.supplements or (layout.extension and after == layout.extension.snap - 1):
            continue
        for d, anchor in _alignment_candidates(layout, target, side):
            try:
                trial = _insert(layout, after, [d], [outer])
            except InvalidPath:
                continue
            snap = trial.line_snaps[k]
            if any(direction_entropy(trial.edge(i)) > 0 for i in (snap.target - 1, snap.target)):
                continue
            if _valid_returns(trial):
                aligned = replace(snap, axial=True, alignment=after + 1, alignment_anchor=anchor)
                trial.line_snaps = trial.line_snaps[:k] + (aligned,) + trial.line_snaps[k + 1:]
                layout = trial
                break
    return layout


def _bump_candidates(layout: Layout, ref: LineSnap, rng: Random | None) -> Iterator[tuple[Circle, Circle]]:
    """Sample E and D, or search the available approach interval on retry."""
    i = ref.target - 1
    if i in layout.supplements:  # Keep the corrected pair and its successor together.
        return
    previous = layout.pegs[i]
    snapped = layout.pegs[ref.target]
    along = layout.arc(ref.target).tangent(ref.point)
    inward = along.perp() * layout.outer_turn
    origin = previous.center - along.perp() * (previous.radius * layout.arc(i).turn)
    available = (ref.point - origin).dot(along)
    margin = .5 * layout.grid.step
    if available <= 2 * margin:
        return

    # Ascending pairs give C < D < E.
    pairs = list(combinations((r for r in layout.grid.radii if r > snapped.radius), 2))
    if rng is not None:
        rng.shuffle(pairs)
    heights = (.38, .62, .85)
    for rd, re in pairs:
        trials = (rng.choice(heights),) if rng is not None else heights
        for fraction in trials:
            # E and D touch externally at center distance re + rd.
            height = rd * fraction
            advance = sqrt(height * (2 * (re + rd) - height))
            room = available - advance - 2 * margin
            if room < 0:
                continue
            # From A to the tip D, the along component is run + advance.
            # Solve for external contact and allow equality at that boundary.
            # Factor (rA + rd)^2 - (rA - rd + height)^2 to avoid cancellation.
            contact = sqrt((2 * rd - height) * (2 * previous.radius + height)) - advance
            # Round outward by a few ulps so a boundary fit cannot penetrate A.
            scale = max(abs(origin.x), abs(origin.y), previous.radius, re, available)
            start = max(margin, contact + 16 * ulp(scale))
            if rng is not None:
                sampled = margin + rng.uniform(.15, .85) * room
                if start > margin + room:
                    continue
                runs = (max(start, sampled),)
            else:
                # D slides along the approach axis. Its normal distance to C
                # is fixed, so the remaining separation must come from that axis.
                normal = (snapped.center - origin).dot(inward) - (rd - height)
                minimum = (rd + snapped.radius) * (1 + EPS)
                gap = sqrt(max(0.0, minimum * minimum - normal * normal))
                limit = available - advance - max(margin, gap)
                if limit < start:
                    continue
                # The separation bound itself gives a degenerate D–C tangent.
                far = limit if gap < margin else start + .9 * (limit - start)
                runs = (start, (start + limit) / 2, far)
            for run in runs:
                e = Circle(origin + along * run - inward * re, re)
                d = Circle(e.center + along * advance + inward * (re + rd - height), rd)
                if (d.center - previous.center).length() >= previous.radius + rd and separated(d, snapped):
                    yield e, d


def _bump(layout: Layout, rng: Random) -> Layout:
    """Insert E and D directly before an existing second-stage circle C."""
    outer = layout.outer_turn
    snaps = list(layout.line_snaps)
    rng.shuffle(snaps)
    # Preserve successful seeded placements. Retry missed fits without redrawing
    # the bump probability or consuming the random numbers reserved for slots.
    for sampler in (rng, None):
        for ref in snaps:
            for e, d in _bump_candidates(layout, ref, sampler):
                try:
                    candidate = _insert(layout, ref.target - 1, [e, d], [-outer, outer], bump=True)
                except InvalidPath:
                    continue
                if _valid_returns(candidate):
                    return candidate
    return layout


def generate(grid: Grid, density: float, prob: float, seed: int,
             rotation_direction: str = "ccw", *, slot_prob: float = DEFAULT_SLOT_PERCENT / 100,
             bump_prob: float = DEFAULT_BUMP_PERCENT / 100) -> Layout:
    """Generate one layout. Density is a percentage and all probabilities are fractions."""
    if rotation_direction not in ("cw", "ccw"):
        raise ValueError("Expected rotation direction cw or ccw")
    outer = CW if rotation_direction == "cw" else CCW
    if not 0 < density <= 100:
        raise ValueError("Expected 0 < density <= 100")
    for name, value in (("cross-prob", prob), ("slot-prob", slot_prob), ("bump-prob", bump_prob)):
        if not 0 <= value <= 1:
            raise ValueError(f"Expected 0 <= {name} <= 1")
    rng = Random(seed if seed >= 0 else str(seed))
    if grid.mode == "nest":
        grid = replace(grid, nest_seed=seed)
    pool = len(grid.nest.sites) if grid.nest is not None else grid.cols * grid.rows
    budget = floor(pool * density / 100 + 0.5)
    if grid.nest is not None:
        # A coarse subdivision can leave too few sites at the requested density.
        budget = max(2, budget)
    if budget < 2:
        raise ValueError("Density too low for this grid. At least 2 pegs are required")
    sites = _sample_sites(grid, budget, rng)
    base = _foundation(grid, sites, rng, outer)
    layout = _second_stage(base, budget, prob, rng)
    if layout.line_snaps and budget >= len(layout.pegs) + 2 and rng.random() < bump_prob:
        layout = _bump(layout, rng)
    if grid.axial_tangents:
        layout = _align_notches(layout, budget)
    remaining = budget - len(layout.pegs)
    if layout.line_snaps and remaining >= 2 and rng.random() < slot_prob:
        modes = [grid.slot_type]
        if grid.slot_type == "random":
            modes = ["open", "closed"]
            rng.shuffle(modes)
        for mode in modes:
            if mode == "open" and remaining >= OPEN_SLOT_PEG_COUNT:
                layout = _open_slot(layout, rng)
            elif mode == "closed":
                layout.cutout = _cutout(layout, rng)
            if layout.open_slot or layout.cutout:
                break
    layout.candidate_count = len(sites)
    return layout


def _bridge_radius_candidates(radii: tuple[float, ...], cap_radius: float, rng: Random) -> list[float]:
    """Shuffle the largest diameter below the cap radius and its immediate neighbors."""
    level = next((i for i in reversed(range(len(radii))) if 2 * radii[i] < cap_radius), None)
    if level is None:
        return []
    choices = list(radii[max(0, level - 1):level + 2])
    rng.shuffle(choices)
    return choices


def _slot_candidates(layout: Layout, rng: Random) -> Iterator[tuple[SlotAnchor, Circle, Vec, float]]:
    """Yield a snapped cap, the axis toward the far end, and the center spacing."""
    pegs = layout.pegs
    indices = layout.foundation
    base_mean = sum(pegs[i].radius for i in indices) / len(indices)
    mean = min(base_mean, sum(c.radius for c in pegs) / len(pegs))
    grid = layout.grid
    snap_corner = grid.slot_snap_type == "corner"
    sample_diameter = grid.slot_snap_type == "diameter"
    radii = grid.radii
    sizes = [r for r in reversed(radii) if r <= .7 * mean]
    outer_turn = layout.outer_turn
    snapped = {frozenset((ref.start, ref.end)) for ref in layout.line_snaps}
    edges = list(range(len(pegs)))
    rng.shuffle(edges)
    for i in edges:
        j = (i + 1) % len(pegs)
        if layout.extension and i == layout.extension.first:
            continue
        if frozenset((i, j)) in snapped:
            continue
        tangent = layout.edge(i)
        length = (tangent.end - tangent.start).length()
        u = tangent.tangent(tangent.start)
        inward = u.perp() * outer_turn
        # A parallel offset can also coincide with another pair's snap line.
        occupied = []
        for ref in layout.line_snaps:
            a = pegs[ref.start].center - tangent.start
            b = pegs[ref.end].center - tangent.start
            if abs(inward.dot(b - a)) <= grid.step * EPS:
                low, high = sorted((u.dot(a), u.dot(b)))
                if low < length and high > 0:
                    occupied.append(inward.dot(a))
        sources = (i, j) if pegs[i].radius != pegs[j].radius else (i,)
        choices = list(product((False, True), sources, (.38, .24)))
        rng.shuffle(choices)
        for at_end, source, ratio in choices:
            offset = pegs[source].radius
            spacing = ratio * length
            origin = tangent.end if at_end else tangent.start
            along = u * -1 if at_end else u
            for radius in sizes:
                if radius > .65 * min(pegs[i].radius, pegs[j].radius):
                    continue
                if radius > spacing:
                    continue
                if spacing + 2 * radius > length:
                    continue
                clearance = max(.68 * grid.step, .6 * radius)
                bridges = (_bridge_radius_candidates(grid.bridge_radii, radius, rng)
                           if sample_diameter else [None])
                for bridge in bridges:
                    depth = offset if bridge is None else 2 * bridge + radius
                    axis_offset = depth + radius if snap_corner else depth
                    if clearance >= axis_offset - radius:
                        continue
                    if any(abs(axis_offset - value) <= grid.step * EPS for value in occupied):
                        continue
                    target = origin + inward * depth
                    tip = target + inward * radius if snap_corner else target
                    near = tip + along * radius
                    contact = target + along * radius if snap_corner else near - inward * radius
                    if bridge is None:
                        bridge = (contact - origin).dot(inward) / 2
                    anchor = SlotAnchor((i, j), source, Line(origin, target), tip, contact, bridge)
                    yield anchor, Circle(near, radius), along, spacing


def _cutout(layout: Layout, rng: Random) -> Cutout | None:
    """Place the second cap and check clearance around the entire inner loop."""
    turns = [-layout.outer_turn] * 2
    for anchor, near, along, spacing in _slot_candidates(layout, rng):
        far = Circle(near.center + along * spacing, near.radius)
        edge = layout.edge(anchor.anchors[0])
        pair = (far, near) if anchor.perpendicular.start == edge.end else (near, far)
        clearance = max(.68 * layout.grid.step, .6 * near.radius)
        envelope = [Circle(c.center, c.radius + clearance) for c in pair]
        if strictly_encloses(layout.path, build_ring(envelope, turns), layout.grid.step * 1e-9):
            return Cutout(anchor.anchors, anchor.radius_source, anchor.perpendicular,
                          anchor.tip, anchor.contact, anchor.bridge_radius, pair, build_ring(pair, turns))
    return None


def _open_slot(layout: Layout, rng: Random) -> Layout:
    """Join the opposite slot wall directly to the far peg of the reference edge."""
    outer = layout.outer_turn
    original_turns = layout.turns
    radii = layout.grid.radii
    previous_radius = dict(zip(radii[1:], radii))
    margin = .25 * layout.grid.step
    for anchor, cap, along, spacing in _slot_candidates(layout, rng):
        i, j = anchor.anchors
        # Preserve correction links and the parallel approach to E through D–C.
        if i in layout.supplements or j in layout.supplements:
            continue
        if layout.extension and layout.extension.first - 1 <= i < layout.extension.snap:
            continue
        h = cap.radius
        edge = layout.edge(i)
        inward = edge.tangent(edge.start).perp() * outer
        origin = anchor.perpendicular.start
        # Adaptive depth leaves the bend tied to the selected outer peg.
        bend = previous_radius.get(layout.pegs[anchor.radius_source].radius)
        radius = anchor.bridge_radius
        if bend is None or bend <= max(h, radius) * (1 + EPS):
            continue
        forward = origin == edge.start
        target = j if forward else i
        sign = 1 if forward else -1

        # The outgoing wall is h from the elbow and tangent to the existing
        # target peg. Solve in the direction from the cap toward the opening.
        elbow = cap.center + along * spacing
        try:
            outlet = common_tangent(Circle(elbow, h), layout.pegs[target],
                                    -outer * sign, original_turns[target] * sign)
        except InvalidPath:
            continue
        direction = outlet.tangent(outlet.start)
        turn = angle(along, direction, -outer * sign)
        if not EPS < turn < pi:
            continue

        # Offset the two axes by the half-width plus each signed radius.
        # The bridge spans the gap from the original edge to the near wall.
        setback = tan(turn / 2)
        if spacing - setback * max(h + radius, bend - h) < margin:
            continue
        offset = along * setback + inward
        bridge = Circle(elbow - offset * (h + radius), radius)
        outside = Circle(elbow + offset * (h - bend), bend)
        if (outlet.end - outside.center).dot(direction) < margin:
            continue

        extra = [bridge, cap, outside]
        turns = [outer, -outer, -outer]
        if not forward:
            extra.reverse()
            turns.reverse()
        try:
            candidate = _insert(layout, i, extra, turns)
        except InvalidPath:
            continue
        if (not contains_point(candidate.path, bridge.center)
                or contains_point(candidate.path, outside.center)):
            continue
        end = (i + 1 + len(extra)) % len(candidate.pegs)
        source = i if anchor.radius_source == i else end
        mouth = (Line(candidate.edge(i).end, edge.end) if forward else
                 Line(edge.start, candidate.edge(i + len(extra)).start))
        candidate.open_slot = OpenSlot(
            (i, end), source, anchor.perpendicular, anchor.tip, anchor.contact,
            bridge_radius=anchor.bridge_radius, first=i + 1, mouth=mouth, reference=edge,
            axis=Line(cap.center, elbow),
            inner_bend=i + 1 + extra.index(bridge), outer_bend=i + 1 + extra.index(outside),
            cap=i + 2)
        if _valid_returns(candidate):
            return candidate
    return layout
