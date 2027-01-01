"""Directed common tangents and analytic intersection checks in SVG coordinates."""

from __future__ import annotations

from dataclasses import dataclass
from math import atan2, cos, hypot, isfinite, log2, pi, sin, sqrt, tau, ulp
from random import Random
from typing import Sequence

CW, CCW = 1, -1  # Positive angles run clockwise in a y-down coordinate system.
EPS = 1e-10


class InvalidPath(ValueError):
    """The proposed geometry is degenerate or would not form a simple ring."""


@dataclass(frozen=True)
class Vec:
    x: float
    y: float

    def __add__(self, other: Vec) -> Vec:
        return Vec(self.x + other.x, self.y + other.y)

    def __sub__(self, other: Vec) -> Vec:
        return Vec(self.x - other.x, self.y - other.y)

    def __mul__(self, factor: float) -> Vec:
        return Vec(self.x * factor, self.y * factor)

    def dot(self, other: Vec) -> float:
        return self.x * other.x + self.y * other.y

    def cross(self, other: Vec) -> float:
        return self.x * other.y - self.y * other.x

    def perp(self) -> Vec:
        return Vec(-self.y, self.x)

    def length(self) -> float:
        return hypot(self.x, self.y)

    def unit(self) -> Vec:
        d = self.length()
        if not d or not isfinite(d):
            raise InvalidPath("Undefined direction")
        return self * (1 / d)


@dataclass(frozen=True)
class Circle:
    center: Vec
    radius: float

    def __post_init__(self):
        if self.radius <= 0 or not all(map(isfinite, (self.radius, self.center.x, self.center.y))):
            raise InvalidPath("A finite center and a positive finite radius are required")


@dataclass(frozen=True)
class Line:
    start: Vec
    end: Vec

    def tangent(self, point: Vec) -> Vec:
        return (self.end - self.start).unit()


def angle(a: Vec, b: Vec, turn: int) -> float:
    return atan2(turn * a.cross(b), a.dot(b)) % tau


@dataclass(frozen=True)
class Arc:
    start: Vec
    end: Vec
    circle: Circle
    turn: int

    @property
    def span(self) -> float:
        c = self.circle.center
        return angle(self.start - c, self.end - c, self.turn)

    @property
    def flags(self) -> tuple[int, int]:
        return int(self.span > pi), int(self.turn == CW)

    def tangent(self, point: Vec) -> Vec:
        return (point - self.circle.center).perp().unit() * self.turn

    def contains_angle(self, point: Vec, tol: float) -> bool:
        c = self.circle.center
        a = angle(self.start - c, point - c, self.turn)
        limit = tol / self.circle.radius
        return a <= self.span + limit or tau - a <= limit

    def svg_parts(self) -> tuple[Arc, ...]:
        # SVG endpoint-to-center conversion is ill-conditioned near a diameter.
        if abs(self.span - pi) > 1e-4:
            return (self,)
        v = self.start - self.circle.center
        a = self.turn * self.span / 2
        mid = self.circle.center + v * cos(a) + v.perp() * sin(a)
        return (Arc(self.start, mid, self.circle, self.turn),
                Arc(mid, self.end, self.circle, self.turn))


Segment = Line | Arc


def separated(a: Circle, b: Circle) -> bool:
    return (b.center - a.center).length() > (a.radius + b.radius) * (1 + EPS)


def direction_entropy(line: Line) -> float:
    """Binary entropy in bits of the squared direction cosines."""
    delta = line.end - line.start
    length = delta.length()
    if not length:
        raise InvalidPath("A zero-length tangent has no direction")
    minor = min(abs(delta.x), abs(delta.y)) / length
    if minor <= EPS:
        return 0.0
    p = minor * minor
    return -p * log2(p) - (1 - p) * log2(1 - p)


def axial_contacts(start: Vec, delta: Vec, offset: Vec, radius: float,
                   before: Circle, after: Circle) -> list[float]:
    """Fractions on an open center segment for axis-aligned internal tangents.

    The new center follows start + t * delta + offset. For opposite turns
    its projection on the tangent normal differs by the sum of the radii.
    The caller checks which directed tangent actually belongs to the path.
    """
    origin = start + offset
    fractions = set()
    tolerance = EPS * delta.length()
    for neighbor in (before, after):
        gap = radius + neighbor.radius
        diff = neighbor.center - origin
        for distance, step in ((diff.x, delta.x), (diff.y, delta.y)):
            if abs(step) <= tolerance:
                # A coincident constraint admits a continuous family. The
                # other axis can still give an exact two-tangent solution.
                if abs(abs(distance) - gap) <= tolerance:
                    fractions.update((.25, .5, .75))
                continue
            for target in (distance - gap, distance + gap):
                t = target / step
                if EPS < t < 1 - EPS:
                    fractions.add(t)
    return sorted(fractions)


def choose_turns(circles: Sequence[Circle], prob: float, rng: Random) -> list[int]:
    """Sample feasible flips. Reserve the last free edge for closing parity."""
    turns = [CW]
    free = [i for i, a in enumerate(circles)
            if separated(a, circles[(i + 1) % len(circles)])]
    flips = {i for i in free[:-1] if rng.random() < prob}
    if len(flips) % 2:
        flips.add(free[-1])
    for i in range(len(circles) - 1):
        turns.append(-turns[-1] if i in flips else turns[-1])
    return turns


def common_tangent(a: Circle, b: Circle, first: int, second: int) -> Line:
    """The unique forward tangent for two prescribed rotations."""
    delta = b.center - a.center
    d = delta.length()
    ra, rb = first * a.radius, second * b.radius
    if d <= abs(ra - rb) + EPS * max(a.radius, b.radius):
        raise InvalidPath("No nondegenerate directed common tangent")
    # n.dot(delta) = ra - rb. The negative root makes perp(n) point forward.
    u = delta.unit()
    k = (ra - rb) / d
    n = u * k - u.perp() * sqrt(max(0.0, (1 - k) * (1 + k)))
    # Avoid cancellation on horizontal and vertical tangents at snapped extrema.
    if abs(n.x) < 8 * ulp(1.0):
        n = Vec(0, 1 if n.y > 0 else -1)
    elif abs(n.y) < 8 * ulp(1.0):
        n = Vec(1 if n.x > 0 else -1, 0)
    return Line(a.center + n * ra, b.center + n * rb)


def _line_line(a: Line, b: Line, tol: float) -> bool:
    def straddles(line: Line, other: Line) -> bool:
        u = line.tangent(line.start)
        p = u.cross(other.start - line.start)
        q = u.cross(other.end - line.start)
        return min(p, q) <= tol and max(p, q) >= -tol

    # Bounding boxes (checked by intersects) also resolve collinear intervals.
    return straddles(a, b) and straddles(b, a)


def _line_arc(line: Line, arc: Arc, tol: float) -> bool:
    u = line.tangent(line.start)
    v = arc.circle.center - line.start
    d = abs(u.cross(v))
    r = arc.circle.radius
    if d > r + tol:
        return False
    h = sqrt(max(0.0, (r - d) * (r + d)))
    length = (line.end - line.start).length()
    return any(-tol <= t <= length + tol and arc.contains_angle(line.start + u * t, tol)
               for t in (u.dot(v) - h, u.dot(v) + h))


def _arc_arc(a: Arc, b: Arc, tol: float) -> bool:
    delta = b.circle.center - a.circle.center
    d = delta.length()
    r, s = a.circle.radius, b.circle.radius
    if d > r + s + tol or d < abs(r - s) - tol:
        return False
    if d <= tol:
        return any(arc.contains_angle(p, tol) for arc, other in ((a, b), (b, a))
                   for p in (other.start, other.end))
    u = delta.unit()
    x = (d + (r - s) * (r + s) / d) / 2
    mid = a.circle.center + u * x
    offset = u.perp() * sqrt(max(0.0, (r - x) * (r + x)))
    return any(a.contains_angle(p, tol) and b.contains_angle(p, tol)
               for p in (mid + offset, mid - offset))


def bounds(seg: Segment) -> tuple[float, float, float, float]:
    """Conservative box. For arcs include the whole construction circle."""
    if isinstance(seg, Arc):
        c, r = seg.circle.center, seg.circle.radius
        return c.x - r, c.y - r, c.x + r, c.y + r
    a, b = seg.start, seg.end
    return min(a.x, b.x), min(a.y, b.y), max(a.x, b.x), max(a.y, b.y)


def intersects(a: Segment, b: Segment, tol: float = EPS) -> bool:
    """Include tangencies and overlapping intervals, even at endpoints."""
    x, y, X, Y = bounds(a)
    u, v, U, V = bounds(b)
    if X + tol < u or U + tol < x or Y + tol < v or V + tol < y:
        return False
    return _overlapping_boxes_intersect(a, b, tol)


def _overlapping_boxes_intersect(a: Segment, b: Segment, tol: float) -> bool:
    if isinstance(a, Line):
        if isinstance(b, Line):
            return _line_line(a, b, tol)
        return _line_arc(a, b, tol)
    if isinstance(b, Line):
        return _line_arc(b, a, tol)
    return _arc_arc(a, b, tol)


def build_ring(circles: Sequence[Circle], turns: Sequence[int], *,
               arc_join: int | None = None) -> list[Segment]:
    """Join directed arcs with tangents, allowing one direct external contact."""
    n = len(circles)
    if n < 2 or n != len(turns) or any(t not in (CW, CCW) for t in turns):
        raise InvalidPath("Expected a rotation for each of at least two circles")
    if arc_join is not None and not 0 <= arc_join < n:
        raise InvalidPath("Invalid arc contact index")
    scale = max(max(abs(c.center.x), abs(c.center.y), c.radius) for c in circles)
    tol = max(64 * ulp(scale), EPS * max(c.radius for c in circles))
    links: list[Line | Vec] = []
    for i, a in enumerate(circles):
        j = (i + 1) % n
        b = circles[j]
        if i == arc_join:
            delta = b.center - a.center
            if turns[i] == turns[j] or abs(delta.length() - (a.radius + b.radius)) > tol:
                raise InvalidPath("Direct contact requires externally tangent opposite turns")
            links.append(a.center + delta.unit() * a.radius)
        else:
            links.append(common_tangent(a, b, turns[i], turns[j]))

    path: list[Segment] = []
    for i, link in enumerate(links):
        j = (i + 1) % n
        following = links[j]
        if isinstance(link, Line):
            if (link.end - link.start).length() <= tol:
                raise InvalidPath("Vanishing tangent")
            path.append(link)
        start = link.end if isinstance(link, Line) else link
        end = following.start if isinstance(following, Line) else following
        if (end - start).length() <= tol:
            raise InvalidPath("Vanishing arc or almost full revolution")
        path.append(Arc(start, end, circles[j], turns[j]))

    for i, segment in enumerate(path):
        previous = path[i - 1]
        if (previous.tangent(previous.end) - segment.tangent(segment.start)).length() > 1e-8:
            raise InvalidPath("Insufficient precision at a contact")

    # The turning number of a simple closed curve must be +1 or -1.
    rotation = sum(arc.turn * arc.span for arc in path if isinstance(arc, Arc))
    if abs(abs(rotation) - tau) > 1e-7:
        raise InvalidPath("Invalid total turn")

    # Adjacent arcs at the direct contact share just their external touch point.
    boxes = [bounds(segment) for segment in path]
    for i, a in enumerate(path):
        x, y, X, Y = boxes[i]
        for j in range(i + 2, len(path)):
            if i == 0 and j == len(path) - 1:
                continue
            u, v, U, V = boxes[j]
            if X + tol < u or U + tol < x or Y + tol < v or V + tol < y:
                continue
            if _overlapping_boxes_intersect(a, path[j], tol):
                raise InvalidPath("Non-adjacent segments meet")
    return path


def contains_point(path: Sequence[Segment], point: Vec) -> bool:
    """Winding test for a point off the boundary, without flattening arcs."""
    winding = 0.0
    for seg in path:
        a, b = seg.start - point, seg.end - point
        if isinstance(seg, Arc) and (seg.circle.center - point).length() < seg.circle.radius:
            # From inside the supporting circle the polar angle is monotone
            # and may turn through more than pi.
            winding += seg.turn * angle(a, b, seg.turn)
        else:
            # A line or a circle viewed from outside spans at most half a turn.
            winding += atan2(a.cross(b), a.dot(b))
    return abs(winding) > pi


def strictly_encloses(outer: Sequence[Segment], inner: Sequence[Segment], tol: float) -> bool:
    """Two simple loops are nested if disjoint and the inner starts inside."""
    return contains_point(outer, inner[0].start) and not any(
        intersects(a, b, tol) for a in outer for b in inner
    )
