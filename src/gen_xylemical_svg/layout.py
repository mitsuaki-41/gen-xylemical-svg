"""Grid-anchored convex bases, tangent notches and interior counters."""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass
from functools import cached_property
from itertools import combinations, count, product, takewhile
from math import acos, atan2, floor, frexp, isfinite, isqrt, ldexp, log, pi, sqrt, tan, tau, ulp
from random import Random
from typing import Iterator

from .geometry import (CCW, CW, EPS, Arc, Circle, InvalidPath, Line, Segment, Vec,
                       angle, build_ring, common_tangent, contains_point, intersects, separated,
                       strictly_encloses)

DEFAULT_MAX_R_PERCENT = 24
DEFAULT_RATIO_ARRAY = (0, 1, 3, 5, 7, 10)
GRID_TYPES = ("square", "triangle")
CYCLE_STEPS = 12
DEFAULT_CYCLE_RATIO = 6.0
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
SNAP_TYPES = ("center", "edge", "horizontal-edge", "vertical-edge")
SLOT_SNAP_TYPES = ("tip", "corner", "diameter")
SLOT_TYPES = ("closed", "open", "random")
OPEN_SLOT_PEG_COUNT = 3
DEFAULT_SLOT_PERCENT = 38
DEFAULT_BUMP_PERCENT = 62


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

    def __post_init__(self):
        _check_indices(self.r_ratio_array)
        _check_cycle_ratio(self.r_ratio_type, self.r_cycle_ratio)
        if self.r_mapping not in RADIUS_MAPPINGS:
            raise ValueError("Unknown radius mapping")
        if self.kind not in GRID_TYPES or min(self.cols, self.rows) < 2:
            raise ValueError("Expected a square or triangular grid of at least 2x2")
        if self.r_type not in ("area-equivalence", "grid-perfect") or self.r_ratio_type not in RATIO_TYPES:
            raise ValueError("Unknown radius type or ratio series")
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

    def lines(self) -> Iterator[Line]:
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

    @property
    def resized_pegs(self) -> list[tuple[int, Circle, Vec]]:
        return [(i, original, anchor)
                for i, (original, anchor) in zip(self.foundation, self.grid_snaps)
                if self.pegs[i].radius < original.radius]

    @property
    def foundation(self) -> list[int]:
        """Indices of the original grid pegs, in cyclic order."""
        excluded = {ref.target for ref in self.line_snaps}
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
    """Sample distinct grid intersections without materializing the whole grid."""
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


def _foundation(grid: Grid, budget: int, rng: Random, outer: int) -> Layout:
    """Keep the sampled sites fixed while fitting a convex first contour."""
    sites = _sample_sites(grid, budget, rng)
    if outer == CCW:
        sites.reverse()
    sizes = grid.foundation_radii
    vertical, horizontal = CARDINALS[:2], CARDINALS[2:]
    edges = {"horizontal-edge": horizontal, "vertical-edge": vertical}.get(grid.snap_type, CARDINALS)
    for _ in range(32 if budget > 2 else 0):
        extrema = rng.choices(edges, k=budget)
        candidates = [grid.place(point, rng.choice(sizes), edge)
                      for point, edge in zip(sites, extrema)]
        order = _exposed_indices(candidates, outer)
        if len(order) < 3:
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
        if _valid_returns(base):
            return base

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


def _tangent(a: Circle, b: Circle, radius: float, fraction: float, side: int) -> tuple[Circle, Vec]:
    delta = b.center - a.center
    point = a.center + delta * fraction
    normal = delta.unit().perp()
    return Circle(point + normal * (side * radius), radius), point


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
    refs = tuple(LineSnap(shift(r.start), shift(r.end), shift(r.target), r.point)
                 for r in layout.line_snaps)
    if reference:
        refs += (LineSnap(shift(reference.start), shift(reference.end), k, reference.point),)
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
                       extension=extension, grid_snaps=layout.grid_snaps)
    if not all(_visible(candidate, ref) for ref in refs):
        raise InvalidPath("A contact would leave its visible arc")
    return candidate


def _draw_pairs(n: int, prob: float, rng: Random) -> list[tuple[int, int]]:
    # Sample all pairs before geometry checks so rejection cannot change other draws.
    pairs = [pair for pair in combinations(range(n), 2) if rng.random() < prob]
    rng.shuffle(pairs)
    return pairs


def _try_snap(layout: Layout, start: int, end: int, rng: Random) -> Layout:
    """Find an open edge for an inward arc tangent to the selected center line."""
    pegs = layout.pegs
    a, b = pegs[start], pegs[end]
    axis = (b.center - a.center).unit()
    turns = layout.turns
    outer = layout.outer_turn
    edges = [i for i in range(len(pegs)) if turns[i] == turns[(i + 1) % len(pegs)] == outer]
    if not edges:
        return layout
    crossings = layout.grid.crossings(a.center, b.center)
    if not crossings:
        return layout
    rng.shuffle(edges)
    # Prefer a gap running along the reference line, retaining diagonal
    # combinations when the nearly parallel gaps are occupied.
    def misalignment(i: int) -> float:
        line = layout.edge(i)
        return abs(axis.cross(line.tangent(line.start)))

    edges.sort(key=misalignment)
    radii = layout.grid.radii
    mean = sum(c.radius for c in pegs) / len(pegs)
    for i in edges:
        j = (i + 1) % len(pegs)
        if pegs[j].radius <= radii[0]:
            continue
        sizes = [r for r in radii if .28 * mean <= r <= .85 * mean and r < pegs[j].radius]
        if not sizes:
            sizes = [radii[0]]
        chord = pegs[j].center - pegs[i].center
        # An inward arc runs opposite the outer turns. Its tangent at the
        # snap point should point along the edge it replaces.
        side = -outer if axis.dot(chord) >= 0 else outer
        # Snap each preferred position to the closest actual crossing.
        targets = (rng.uniform(.28, .72), .5, .25, .75)
        # Measure from the opposite end in CCW mode, even when reversing
        # the foundation leaves the same diagonal at the same pair indices.
        if outer == CCW:
            targets = tuple(1 - t for t in targets)
        choices = [min(crossings, key=lambda t: abs(t - target)) for target in targets]
        # Only the two adjacent arcs and the link between them change.
        # Test the new notch against the unchanged contour before rebuilding
        # the whole ring and both clearance contours for each attempted snap.
        before, after = layout.arc(i), layout.arc(j)
        link = layout.edge(i)
        fixed = [s for s in layout.path if s is not before and s is not after and s is not link]
        for fraction in dict.fromkeys(choices):
            radius = rng.choice(sizes)
            peg, point = _tangent(a, b, radius, fraction, side)
            if not separated(pegs[i], peg) or not separated(peg, pegs[j]):
                continue
            try:
                incoming = common_tangent(pegs[i], peg, outer, -outer)
                outgoing = common_tangent(peg, pegs[j], -outer, outer)
                notch = Arc(incoming.end, outgoing.start, peg, -outer)
                if not notch.contains_angle(point, 0):
                    continue
                if any(intersects(part, s, 0) for s in fixed for part in (incoming, outgoing, notch)):
                    continue
                return _insert(layout, i, [peg], [-outer], LineSnap(start, end, i + 1, point))
            except InvalidPath:
                continue
    return layout


def _second_stage(base: Layout, budget: int, prob: float, rng: Random) -> Layout:
    """Sample each unordered pair once, then fit the snaps and their return arcs."""
    pairs = _draw_pairs(len(base.pegs), prob, rng)
    # Fit the whole contour first. If it fails, replay the same pair draws
    # with alternative positions, admitting only individually repairable steps.
    outline = base
    for incremental in (False, True):
        layout = base
        for i, j in pairs:
            if len(layout.pegs) >= budget:
                break
            indices = layout.foundation
            trial = _try_snap(layout, indices[i], indices[j], rng)
            if trial is layout:
                continue
            if incremental:
                corrected = _fit_returns(trial)
                if corrected is None:
                    continue
                outline = corrected
            # Keep C out of subsequent snap trials.
            layout = trial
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
        if _valid_returns(candidate):
            return candidate
    return None


def _supplement(layout: Layout, *, clearance_scale: float = 1) -> Layout:
    """Split tight turns at A, keeping its outgoing sweep at most a half-turn."""
    outer = layout.outer_turn
    # Traverse the original edges backwards. A newly inserted C is never
    # reconsidered as an A or B on this pass, including at the closing seam.
    for i in reversed(range(len(layout.pegs))):
        arc = layout.arc(i)
        if arc.turn != outer or arc.span < pi - EPS:
            continue
        a, b = layout.pegs[i], layout.pegs[(i + 1) % len(layout.pegs)]
        if not contains_point(layout.path, a.center):
            continue
        # Keep the original centers, so every reference line and snap stays
        # fixed. Start at A's current size, then go down one level at a time.
        smaller = [r for r in layout.grid.foundation_radii if r < a.radius]
        previous = layout.pegs[i - 1]
        previous_turn = layout.turns[i - 1]
        for radius in (a.radius, *reversed(smaller)):
            anchor = Circle(a.center, radius)
            try:
                # Resizing A also changes its incoming tangent.
                line = common_tangent(previous, anchor, previous_turn, outer)
                incoming = line.tangent(line.end)
                delta = b.center - a.center
                # The outer tangent of equal circles is parallel to AC.
                if angle(incoming, delta, outer) > pi + EPS:
                    delta = incoming * -delta.length()
                c = Circle(a.center + delta * .38, radius)
                candidate = _insert(layout, i, [c], [outer], anchor=anchor,
                                    clearance_scale=clearance_scale)
            except InvalidPath:
                continue
            if candidate.arc(i).span <= pi + EPS:
                candidate.supplements += (i + 1,)
                layout = candidate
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
            if rng is not None:
                runs = (margin + rng.uniform(.15, .85) * room,)
            else:
                # D slides along the approach axis. Its normal distance to C
                # is fixed, so the remaining separation must come from that axis.
                normal = (snapped.center - origin).dot(inward) - (rd - height)
                minimum = (rd + snapped.radius) * (1 + EPS)
                gap = sqrt(max(0.0, minimum * minimum - normal * normal))
                limit = available - advance - max(margin, gap)
                if limit < margin:
                    continue
                # The separation bound itself gives a degenerate D–C tangent.
                far = limit if gap < margin else margin + .9 * (limit - margin)
                runs = (margin, (margin + limit) / 2, far)
            for run in runs:
                e = Circle(origin + along * run - inward * re, re)
                d = Circle(e.center + along * advance + inward * (re + rd - height), rd)
                if separated(d, snapped):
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
    budget = floor(grid.cols * grid.rows * density / 100 + 0.5)
    if budget < 2:
        raise ValueError("Density too low for this grid. At least 2 pegs are required")
    base = _foundation(grid, budget, rng, outer)
    layout = _second_stage(base, budget, prob, rng)
    if layout.line_snaps and budget >= len(layout.pegs) + 2 and rng.random() < bump_prob:
        layout = _bump(layout, rng)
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
    layout.candidate_count = budget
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
