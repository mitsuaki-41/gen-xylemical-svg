"""Check both the analytical ring and the geometry encoded in the SVG file."""

import math
from dataclasses import replace
from functools import partial
from itertools import combinations, islice, product
from random import Random
import unittest
from unittest.mock import patch
from xml.etree import ElementTree as ET

from gen_xylemical_svg.geometry import (
    Arc, CCW, CW, Circle, InvalidPath, Line, Vec, build_ring, choose_turns,
    axial_contacts, common_tangent, contains_point, direction_entropy, intersects, strictly_encloses,
)
from gen_xylemical_svg.layout import (
    CARDINALS, RATIO_TYPES, SLOT_SNAP_TYPES, SNAP_TYPES, Grid, Layout, _bridge_radius_candidates,
    _align_notches, _alignment_candidates, _insert, _cutout, _draw_pairs, _exposed_indices, _ratio_series, _sample_sites,
    _fit_pairs, _second_stage, _snap_candidates, _supplement, _try_snap, generate, snap,
)
from gen_xylemical_svg.nested_grid import _parents
from gen_xylemical_svg.render_svg import path_data, render_svg


CONSECUTIVE = (0, 1, 2, 3, 4, 5)
# Keep the radius series and pair selection fixed for seeded geometry regressions.
axial_grid = partial(Grid, axial_tangents=True, center_line_mode="all", r_cycle_ratio=6)
golden_grid = partial(Grid, axial_tangents=True, center_line_mode="all", r_ratio_type="golden")
consecutive_grid = partial(golden_grid, r_ratio_array=CONSECUTIVE)
# With a mean gap of two, each selected level multiplies the radius by the base.
two_step_grid = partial(golden_grid, snap_type="vertical-edge", r_ratio_array=(0, 2, 4, 6, 8, 10))


def decode_path(data):
    """Reconstruct each SVG center independently from the chord and flags."""
    tokens = iter(data.split())

    def point():
        return Vec(float(next(tokens)), float(next(tokens)))

    assert next(tokens) == "M"
    p = point()
    result = []
    for op in tokens:
        if op == "Z":
            assert next(tokens, None) is None
            return result
        if op == "L":
            q = point()
            result.append(Line(p, q))
        else:
            assert op == "A"
            r = float(next(tokens))
            assert float(next(tokens)) == r and next(tokens) == "0"
            large, sweep = int(next(tokens)), int(next(tokens))
            assert large in (0, 1) and sweep in (0, 1)
            q = point()
            chord = q - p
            height = math.sqrt(r**2 - chord.length()**2 / 4)
            normal = chord.perp().unit() * (1 if large != sweep else -1)
            center = (p + q) * 0.5 + normal * height
            result.append(Arc(p, q, Circle(center, r), CW if sweep else CCW))
        p = q
    raise AssertionError("Missing Z")


class GeometryTests(unittest.TestCase):
    def assert_simple_c1(self, path):
        for i, current in enumerate(path):
            previous = path[i - 1]  # Includes the closing seam.
            self.assertEqual(previous.end, current.start)
            t1 = previous.tangent(previous.end)
            t2 = current.tangent(current.start)
            self.assertLess((t1 - t2).length(), 1e-8)
            for j in range(i + 2, len(path)):
                if not (i == 0 and j == len(path) - 1):
                    self.assertFalse(intersects(current, path[j], 1e-12))
        turn = sum(s.turn * s.span for s in path if isinstance(s, Arc))
        self.assertAlmostEqual(abs(turn), math.tau, places=7)

    def test_radial_origin_survives_later_insertions(self):
        for kind, mode, axial, direction, seed in (
                ("square", "regular", False, "ccw", 14),
                ("square", "nest", True, "cw", 0),
                ("triangle", "regular", True, "ccw", 3),
                ("triangle", "nest", False, "cw", 0)):
            with self.subTest(kind=kind, mode=mode):
                grid = Grid(kind=kind, mode=mode, axial_tangents=axial, r_cycle_ratio=6,
                            slot_type="open" if axial else "closed", center_line_mode="radial")
                opts = dict(slot_prob=1, bump_prob=1) if axial else {}
                glyph = generate(grid, 15, .62, seed, direction, **opts)
                self.assertEqual(glyph, generate(grid, 15, .62, seed, direction, **opts))
                self.assertEqual(glyph.grid_snaps, generate(grid, 15, 0, seed, direction).grid_snaps)
                refs = glyph.line_snaps
                self.assertGreaterEqual(len(refs), 2)
                self.assertEqual(len({r.start for r in refs}), 1)
                self.assertEqual(len({r.end for r in refs}), len(refs))
                if axial:
                    self.assertIsNotNone(glyph.open_slot)
                    self.assertTrue(any(r.alignment is not None for r in refs))
                for ref in refs:
                    self.assertTrue({ref.start, ref.end}.issubset(glyph.foundation))
                    origin = glyph.pegs[ref.start].center
                    axis = (glyph.pegs[ref.end].center - origin).unit()
                    self.assertAlmostEqual((ref.point - origin).cross(axis), 0)
                    self.assertTrue(glyph.arc(ref.target).contains_angle(ref.point, 0))
                self.assert_simple_c1(decode_path(path_data(glyph.path)))

    def test_radial_origin_precedes_probability_draws(self):
        base = generate(Grid(r_cycle_ratio=6, center_line_mode="radial"), 15, 0, 9)
        n = len(base.pegs)
        for prob in (0, .4, 1):
            expected = Random(73)
            origin = expected.randrange(n)
            pairs = [(origin, j) for j in range(n) if j != origin and expected.random() < prob]
            expected.shuffle(pairs)
            rng = Random(73)
            # A full budget isolates the random draws from later fitting.
            _second_stage(base, n, prob, rng)
            self.assertEqual(rng.getstate(), expected.getstate())
            rng = Random(73)
            rng.randrange(n)
            self.assertEqual(_draw_pairs(n, prob, rng, origin=origin), pairs)

    def test_radial_max_fits_both_endpoints_of_each_drawn_pair(self):
        base = generate(Grid(r_cycle_ratio=6, center_line_mode="radial-max"), 15, 0, 9)
        pairs = [(0, 2), (1, 2), (2, 3), (0, 4), (1, 4)]
        with patch("gen_xylemical_svg.layout._draw_pairs", return_value=pairs) as draw, \
             patch("gen_xylemical_svg.layout._fit_pairs", return_value=base) as fit:
            result = _second_stage(base, 25, .62, Random(1))
        draw.assert_called_once()
        self.assertIsNone(draw.call_args.kwargs["origin"])
        groups = [call.args[2] for call in fit.call_args_list]
        self.assertCountEqual(groups, [
            [(0, 2), (0, 4)], [(1, 2), (1, 4)], [(2, 0), (2, 1), (2, 3)],
            [(3, 2)], [(4, 0), (4, 1)],
        ])
        self.assertIs(result, base)

    def test_radial_max_scores_accepted_snaps_after_turn_corrections(self):
        grid = Grid(r_cycle_ratio=6, center_line_mode="radial-max")
        counts = {}

        def fit(base, budget, pairs, rng):
            trial = _fit_pairs(base, budget, pairs, rng)
            counts[pairs[0][0]] = (len(pairs), len(trial.line_snaps))
            return trial

        with patch("gen_xylemical_svg.layout._draw_pairs", wraps=_draw_pairs) as draw, \
             patch("gen_xylemical_svg.layout._fit_pairs", side_effect=fit):
            glyph = generate(grid, 15, .62, 4)
        draw.assert_called_once()
        self.assertEqual(len(counts), len(glyph.foundation))
        # Five candidates produce only three contacts. A later origin fits all four.
        self.assertIn((5, 3), counts.values())
        self.assertEqual(len(glyph.line_snaps), 4)
        self.assertEqual(len({ref.start for ref in glyph.line_snaps}), 1)
        origin = glyph.foundation.index(glyph.line_snap.start)
        self.assertEqual(counts[origin], (4, 4))
        self.assert_simple_c1(glyph.path)

    def test_radial_max_chooses_once_among_all_tied_best_fits(self):
        base = generate(Grid(r_cycle_ratio=6, center_line_mode="radial-max"), 15, 0, 1)
        rng = Random(3)
        trials = []

        def fit(layout, budget, pairs, random):
            self.assertIs(layout, base)
            trials.append(_fit_pairs(layout, budget, pairs, random))
            return trials[-1]

        with patch("gen_xylemical_svg.layout._fit_pairs", side_effect=fit), \
             patch.object(rng, "choice", wraps=rng.choice) as choose:
            result = _second_stage(base, 25, .62, rng)
        maximum = max(len(t.line_snaps) for t in trials)
        winners = [t for t in trials if len(t.line_snaps) == maximum]
        self.assertGreater(len(winners), 1)
        self.assertLess(len(winners), len(trials))
        draws = [call.args[0] for call in choose.call_args_list if isinstance(call.args[0][0], Layout)]
        self.assertEqual(draws, [winners])
        self.assertIn(result, winners)
        self.assertEqual(_second_stage(base, 25, .62, Random(3)), result)

    def test_radial_origin_stays_fixed_when_only_one_line_fits(self):
        grid = Grid(r_cycle_ratio=6, center_line_mode="radial")
        with patch("gen_xylemical_svg.layout._draw_pairs", wraps=_draw_pairs) as draw:
            glyph = generate(grid, 15, 1, 45)
        draw.assert_called_once()
        origin = draw.call_args.kwargs["origin"]
        self.assertEqual(len(glyph.line_snaps), 1)
        self.assertEqual(glyph.line_snap.start, glyph.foundation[origin])
        self.assert_simple_c1(glyph.path)

    def test_radial_sparse_draw_keeps_a_single_valid_line(self):
        for mode in ("radial", "radial-max"):
            glyph = generate(Grid(r_cycle_ratio=6, center_line_mode=mode), 15, .02, 15)
            self.assertEqual(len(glyph.line_snaps), 1)
            self.assert_simple_c1(glyph.path)
        with self.assertRaisesRegex(ValueError, "center line"):
            Grid(center_line_mode="unknown")

    def test_direction_entropy_is_scale_and_sign_independent(self):
        origin = Vec(0, 0)
        def entropy(x, y):
            return direction_entropy(Line(origin, Vec(x, y)))

        self.assertEqual(entropy(1, 0), 0)
        self.assertEqual(entropy(0, -2), 0)
        self.assertAlmostEqual(entropy(-1, 1), 1)
        self.assertAlmostEqual(entropy(-3, 4), entropy(40, 30))
        self.assertLess(entropy(1, 7), entropy(3, 4))
        with self.assertRaises(InvalidPath):
            entropy(0, 0)

    def test_grid_crossings_exclude_ends_and_merge_shared_vertices(self):
        grid = Grid(5, 5, 1)
        self.assertEqual(grid.crossings(Vec(0, 0), Vec(4, 4)), [.25, .5, .75])
        self.assertEqual(grid.crossings(Vec(0, 1), Vec(4, 1)), [.25, .5, .75])
        self.assertEqual(grid.crossings(Vec(0, 0), Vec(1, 0)), [])
        self.assertEqual(grid.crossings(Vec(-1, -1), Vec(5, -1)), [])
        self.assertEqual(grid.crossings(Vec(0, 0), Vec(2, 1)), [.5])
        iso = Grid(5, 5, 1, "triangle")
        # The two diagonal directions cross a horizontal segment halfway
        # between adjacent columns, in addition to the vertical grid lines.
        hits = iso.crossings(Vec(0, 1.25), Vec(4 * iso.pitch, 1.25))
        self.assertEqual([round(t, 10) for t in hits], [i/8 for i in range(1, 8)])

    def test_default_notches_use_only_grid_crossings(self):
        with patch("gen_xylemical_svg.layout._align_notches", side_effect=AssertionError("extra D")):
            for kind, mode in product(("square", "triangle"), ("regular", "nest")):
                glyph = generate(Grid(kind=kind, mode=mode), 15, .62, 0)
                self.assertTrue(glyph.line_snaps)
                self.assert_simple_c1(glyph.path)
                for ref in glyph.line_snaps:
                    a, b = (glyph.pegs[i].center for i in (ref.start, ref.end))
                    hits = glyph.grid.crossings(a, b)
                    self.assertTrue(any((a + (b - a) * t - ref.point).length() < 1e-8 for t in hits))
                    self.assertIsNone(ref.alignment)
                    self.assertTrue(glyph.arc(ref.target).contains_angle(ref.point, 0))

    def test_seed_1462_prefers_right_angles_at_d(self):
        glyph = generate(golden_grid(mode="nest"), 15, .62, 1462)
        aligned = [r.alignment for r in glyph.line_snaps if r.alignment is not None]
        self.assertTrue(aligned)
        for d in aligned:
            incoming, outgoing = glyph.edge(d - 1), glyph.edge(d)
            self.assertAlmostEqual(incoming.tangent(incoming.end).dot(outgoing.tangent(outgoing.start)), 0)
            self.assertAlmostEqual(glyph.arc(d).span, math.pi / 2)
        self.assert_simple_c1(glyph.path)

    def test_right_angle_precedes_a_feasible_oblique_grid_snap(self):
        pegs = [Circle(Vec(0, 0), .75)] + [Circle(Vec(*p), 1) for p in
                ((9, 7), (6, 15), (-10, 15), (-10, -8), (-1.75, -8))]
        path = build_ring(pegs, [CCW] + [CW] * 5)
        base = Layout(axial_grid(12, 12, 1.75), pegs, path)
        right, oblique = islice(_alignment_candidates(base, 0, 1), 2)
        self.assertIsNone(right[1])
        self.assertEqual(oblique[1], Vec(8.75, 1.75))
        for (circle, _), square in ((right, True), (oblique, False)):
            trial = _insert(base, 0, [circle], [CW])
            self.assertEqual(math.isclose(trial.arc(1).span, math.pi / 2), square)
            self.assert_simple_c1(trial.path)

    def test_return_target_survives_later_insertions(self):
        glyph = generate(axial_grid(slot_type="open"), 15, .62, 39, bump_prob=1, slot_prob=1)
        order = sorted([*glyph.foundation, *(ref.target for ref in glyph.line_snaps)])
        self.assertIn(0, glyph.supplement_targets)
        self.assertTrue(any(j != (k + 2) % len(glyph.pegs)
                            for k, j in zip(glyph.supplements, glyph.supplement_targets)))
        for k, j in zip(glyph.supplements, glyph.supplement_targets):
            self.assertEqual(j, order[(order.index(k - 1) + 2) % len(order)])
            a, e, b = glyph.pegs[k-1], glyph.pegs[k], glyph.pegs[j]
            self.assertAlmostEqual((e.center - a.center).length(), .38 * (b.center - a.center).length())
        root = ET.fromstring(render_svg(glyph, 39, guides=True))
        targets = root.find("{*}metadata").get("supplementTargets")
        self.assertEqual(tuple(map(int, targets.split())), glyph.supplement_targets)
        self.assert_simple_c1(glyph.path)

    def test_axial_positions_for_a_horizontal_center_line(self):
        # C = (20t, 1). A vertical common internal tangent requires a
        # horizontal center separation equal to the sum of radii.
        a, b = Circle(Vec(1, 4), 1), Circle(Vec(16, 7), 2)
        roots = axial_contacts(Vec(0, 0), Vec(20, 0), Vec(0, 1), 1, a, b)
        self.assertEqual(roots, [3/20, 13/20, 19/20])
        # A coincident constraint has no single root. Include interior trials.
        roots = axial_contacts(Vec(0, 0), Vec(0, 10), Vec(1, 0), 1, Circle(Vec(3, 0), 1), b)
        self.assertIn(.5, roots)
        self.assertTrue(all(0 < t < 1 for t in roots))

    def test_snap_choices_prioritize_low_entropy_then_allow_diagonals(self):
        base = generate(axial_grid(), 15, 0, 0)
        scores = []
        for trial in _snap_candidates(base, 0, 1, Random(0)):
            ref = trial.line_snap
            scores.append(sorted(direction_entropy(trial.edge(i))
                                 for i in (ref.target - 1, ref.target)))
            self.assertEqual(ref.axial, scores[-1][0] == 0)
        self.assertEqual(scores, sorted(scores))
        self.assertEqual(scores[0][0], 0)
        self.assertGreater(scores[-1][0], 0)

    def test_axial_mode_is_independent_of_grid_intersections(self):
        with patch.object(Grid, "crossings", side_effect=AssertionError("grid lookup")):
            for kind, mode in product(("square", "triangle"), ("regular", "nest")):
                layout = generate(axial_grid(kind=kind, mode=mode), 15, .62, 0)
                self.assertTrue(any(ref.axial for ref in layout.line_snaps))
                self.assert_simple_c1(layout.path)
                for ref in layout.line_snaps:
                    p = ref.point
                    circle = layout.pegs[ref.target]
                    u = (layout.pegs[ref.end].center - layout.pegs[ref.start].center).unit()
                    self.assertAlmostEqual((p - circle.center).length(), circle.radius)
                    self.assertAlmostEqual((p - circle.center).dot(u), 0)
                    if ref.axial:
                        edges = (layout.edge(ref.target - 1), layout.edge(ref.target))
                        self.assertTrue(any(min(abs(e.start.x - e.end.x), abs(e.start.y - e.end.y))
                                            < 1e-8 for e in edges))
                if kind == "square" and mode == "regular":
                    self.assertTrue(any(not r.axial for r in layout.line_snaps))
                    self.assertTrue(any(min(r.point.x % 18, r.point.y % 18) > .01
                                        for r in layout.line_snaps if r.axial))

    def test_notch_alignment_on_both_sides_and_after_slot_insertion(self):
        sides = set()
        diagonal_approach = False
        for seed, direction in ((0, "cw"), (0, "ccw"), (5, "ccw"), (49, "ccw")):
            grid = axial_grid(slot_type="open")
            layout = generate(grid, 15, .62, seed, direction, bump_prob=1, slot_prob=int(seed == 49))
            if seed == 5:
                self.assertIn(len(layout.pegs) - 1, [r.alignment for r in layout.line_snaps])
            if seed == 49:
                self.assertIsNotNone(layout.open_slot)
                self.assertIsNotNone(layout.extension)
            corrections = [r for r in layout.line_snaps if r.alignment is not None]
            self.assertTrue(corrections)
            for ref in corrections:
                c, d = ref.target, ref.alignment
                side = d - c
                sides.add(side)
                if layout.open_slot:
                    self.assertLess(layout.open_slot.first, d)
                neighbor = (d + side) % len(layout.pegs)
                self.assertEqual(layout.pegs[d].radius, layout.pegs[neighbor].radius)
                self.assertEqual(layout.arc(d).turn, -layout.arc(c).turn)
                self.assertEqual(layout.arc(d).turn, layout.arc(neighbor).turn)
                self.assertNotIn(d, layout.foundation)
                self.assertTrue(layout.arc(c).contains_angle(ref.point, 0))
                self.assertIsNone(ref.alignment_anchor)
                for i in (c - 1, c):
                    self.assertEqual(direction_entropy(layout.edge(i)), 0)
                diagonal_approach |= direction_entropy(layout.edge(d - 1 if side < 0 else d)) > 0
            self.assert_simple_c1(decode_path(path_data(layout.path)))
        self.assertEqual(sides, {-1, 1})
        self.assertTrue(diagonal_approach)

    def test_alignment_prefers_exact_grid_snaps(self):
        for mode, seed in (("center", 26), ("edge", 7), ("horizontal-edge", 7), ("vertical-edge", 1)):
            with self.subTest(mode=mode):
                grid = consecutive_grid(snap_type=mode, r_ratio_type="natural", multiplier=math.sqrt(2))
                glyph = generate(grid, 15, .62, seed, bump_prob=0, slot_prob=0)
                ref = next(r for r in glyph.line_snaps if r.alignment_anchor is not None)
                d = glyph.pegs[ref.alignment]
                anchor = ref.alignment_anchor
                self.assertIn(anchor, {grid.point(i, j) for i in range(grid.cols) for j in range(grid.rows)})
                self.assertNotIn(anchor, {p for _, p in glyph.grid_snaps})
                offset = anchor - d.center
                if mode == "center":
                    self.assertEqual(offset, Vec(0, 0))
                else:
                    self.assertAlmostEqual(offset.length(), d.radius)
                    self.assertEqual(offset.x * offset.y, 0)
                    if mode == "horizontal-edge":
                        self.assertEqual(offset.y, 0)
                    if mode == "vertical-edge":
                        self.assertEqual(offset.x, 0)
                root = ET.fromstring(render_svg(glyph, seed, guides=True))
                snap = root.find(f".//{{*}}snap[@alignment='{ref.alignment}']")
                self.assertEqual(Vec(float(snap.get("anchorX")), float(snap.get("anchorY"))), anchor)
                self.assertIsNotNone(root.find(f".//*[@id='alignment-{ref.alignment}']"))
                self.assertIsNotNone(root.find(f".//*[@id='alignment-anchor-{ref.alignment}']"))

    def test_nested_alignment_keeps_the_original_grid_draw(self):
        for kind, seed in (("square", 2), ("triangle", 0)):
            grid = axial_grid(kind=kind, mode="nest")
            base = generate(grid, 15, 0, seed)
            glyph = generate(grid, 15, .62, seed, bump_prob=.62)
            self.assertEqual(glyph.grid_snaps, base.grid_snaps)
            self.assertEqual(len(glyph.foundation), len(base.pegs))
            aligned = [ref for ref in glyph.line_snaps if ref.alignment is not None]
            self.assertTrue(aligned)
            for ref in aligned:
                for i in (ref.target - 1, ref.target):
                    self.assertEqual(direction_entropy(glyph.edge(i)), 0)
            self.assert_simple_c1(glyph.path)

    def test_alignment_respects_budget_and_leaves_center_contacts_fixed(self):
        with patch("gen_xylemical_svg.layout._align_notches", side_effect=lambda g, budget: g):
            base = generate(axial_grid(), 15, .62, 0, bump_prob=0, slot_prob=0)
        self.assertIs(_align_notches(base, len(base.pegs)), base)
        result = _align_notches(base, len(base.pegs) + 1)
        self.assertEqual(len(result.pegs), len(base.pegs) + 1)
        self.assertEqual(result.grid_snaps, base.grid_snaps)
        for old, new in zip(base.line_snaps, result.line_snaps):
            self.assertEqual(base.pegs[old.target], result.pegs[new.target])
            self.assertEqual(old.point, new.point)
            if new.alignment is not None:
                self.assertEqual(sum(direction_entropy(base.edge(i)) == 0
                                     for i in (old.target - 1, old.target)), 1)
                self.assertIs(_align_notches(result, len(result.pegs) + 1), result)

    def test_directed_tangents(self):
        a, b = Circle(Vec(1, 1), 2), Circle(Vec(5, 4), 1)
        for first in (CW, CCW):
            for second in (CW, CCW):
                line = common_tangent(a, b, first, second)
                for c, p, turn in ((a, line.start, first), (b, line.end, second)):
                    radial = p - c.center
                    self.assertAlmostEqual(radial.length(), c.radius)
                    self.assertAlmostEqual(radial.dot(line.end - line.start), 0)
                    self.assertGreater(radial.cross(line.end - line.start) * turn, 0)

    def test_overlap_touch_containment_and_coincidence(self):
        a = Circle(Vec(0, 0), 3)
        for d in (2.5, 4):
            b = Circle(Vec(d, 0), 1)
            self.assert_simple_c1(build_ring([a, b], [CW, CW]))
            with self.assertRaises(InvalidPath):
                common_tangent(a, b, CW, CCW)
        for b in (a, Circle(Vec(1, 0), 1), Circle(Vec(2, 0), 1)):
            with self.assertRaises(InvalidPath):
                common_tangent(a, b, CW, CW)
        with self.assertRaises(InvalidPath):
            Circle(Vec(1, 2), 0)

    def test_flip_parity_with_overlapping_seam(self):
        pegs = [Circle(Vec(x, 0), 1) for x in (0, 4, 9, 1)]
        self.assertEqual(choose_turns(pegs, 0, Random(0)), [CW] * 4)
        self.assertEqual(choose_turns(pegs, 1, Random(0)), [CW, CCW, CW, CW])
        count = sum(choose_turns(pegs, .4, Random(i))[1] == CCW for i in range(1000))
        self.assertLess(abs(count - 400), 50)

    def test_flags_and_diameter_split(self):
        c = Circle(Vec(0, 0), 1)
        a, b = Vec(1, 0), Vec(0, 1)
        self.assertEqual(Arc(a, b, c, CW).flags, (0, 1))
        self.assertEqual(Arc(a, b, c, CCW).flags, (1, 0))
        self.assertEqual(Arc(b, a, c, CW).flags, (1, 1))
        self.assertEqual(Arc(b, a, c, CCW).flags, (0, 0))
        ring = build_ring([c, Circle(Vec(3, 0), 1)], [CW, CW])
        self.assertEqual(path_data(ring).count(" A "), 4)
        self.assert_simple_c1(decode_path(path_data(ring)))

    def test_intersections_and_touches(self):
        c = Circle(Vec(0, 0), 1)
        lower = Arc(Vec(1, 0), Vec(-1, 0), c, CW)
        upper = Arc(lower.start, lower.end, c, CCW)
        line = Line(Vec(-2, 1), Vec(2, 1))
        self.assertTrue(intersects(line, lower))
        self.assertFalse(intersects(upper, line))
        self.assertTrue(intersects(Line(Vec(0, 0), Vec(0, 2)), line))
        self.assertTrue(intersects(Line(Vec(1, 1), Vec(3, 1)), line))
        self.assertFalse(intersects(Line(Vec(3, 1), Vec(4, 1)), line))
        self.assertTrue(intersects(lower, Arc(Vec(0, 1), Vec(-1, 0), c, CW)))
        self.assertFalse(intersects(upper, Arc(Vec(.6, .8), Vec(-.6, .8), c, CW)))
        for y in (1, 2):
            other = Arc(Vec(-1, y), Vec(1, y), Circle(Vec(0, y), 1), CW)
            self.assertTrue(intersects(lower, other))
            self.assertFalse(intersects(upper, other))

    def test_reject_bow_tie_and_zero_arc(self):
        for points in ([(0, 0), (4, 4), (0, 4), (4, 0)], [(0, 0), (1, 0), (2, 0)]):
            with self.assertRaises(InvalidPath):
                build_ring([Circle(Vec(*p), 0.1) for p in points], [CW] * len(points))

    def test_generated_paths_including_serialized_arcs(self):
        for kind in ("square", "triangle"):
            for seed in range(12):
                for prob in (0, .4, 1):
                    with self.subTest(kind=kind, seed=seed, prob=prob):
                        layout = generate(Grid(kind=kind), 38.2, prob, seed)
                        self.assertLessEqual(len(layout.pegs), 126)
                        self.assertEqual(len(set(layout.pegs)), len(layout.pegs))
                        self.assertEqual(len(layout.pegs) * 2 - bool(layout.extension), len(layout.path))
                        arcs = [s for s in layout.path if isinstance(s, Arc)]
                        self.assertEqual([arc.circle for arc in arcs], layout.pegs[1:] + layout.pegs[:1])
                        self.assertEqual(layout.outer_turn, CCW)
                        self.assertEqual(any(a.turn == -layout.outer_turn for a in arcs),
                                         bool(layout.line_snaps))
                        for i, arc in enumerate(arcs):
                            a, b = arcs[i-1].circle, arc.circle
                            if layout.extension and i == layout.extension.first:
                                self.assertAlmostEqual((a.center - b.center).length(), a.radius + b.radius)
                                self.assertEqual(arcs[i-1].end, arc.start)
                            elif (a.center - b.center).length() <= a.radius + b.radius:
                                self.assertEqual(arcs[i-1].turn, arc.turn)
                        self.assert_simple_c1(layout.path)
                        self.assert_simple_c1(decode_path(path_data(layout.path)))

    def test_direction_changes_construction_and_contacts(self):
        grid, seed = two_step_grid(max_r_percent=25), 9
        versions = []
        for direction, turn in (("cw", CW), ("ccw", CCW)):
            base = generate(grid, 24, 0, seed, direction)
            glyph = generate(grid, 24, .38, seed, direction)
            self.assertEqual(glyph, generate(grid, 24, .38, seed, direction))
            self.assertEqual(base.turns, [turn] * len(base.pegs))
            self.assertEqual(glyph.turns[0], turn)
            self.assertTrue(glyph.supplements)
            self.assertTrue(glyph.line_snaps)
            versions.append((set(base.pegs), {s.point for s in glyph.line_snaps},
                             {glyph.pegs[i].center for i in glyph.supplements},
                             {s.start for s in glyph.path}))
        # Reversing a finished path would leave all four sets unchanged.
        for a, b in zip(*versions):
            self.assertNotEqual(a, b)

    def test_slot_placement_preserves_foundation_and_unique_snaps(self):
        for mode, seed in (("closed", 1), ("closed", 0), ("open", 1), ("open", 3)):
            grid = golden_grid(slot_type=mode)
            glyph = generate(grid, 15, .62, seed, slot_prob=1)
            base = generate(grid, 15, 0, seed)
            self.assertEqual(glyph.grid_snaps, base.grid_snaps)
            self.assertTrue(glyph.line_snaps)
            self.assertEqual(len({(r.start, r.end) for r in glyph.line_snaps}), len(glyph.line_snaps))
            for ref in glyph.line_snaps:
                self.assertTrue(glyph.arc(ref.target).contains_angle(ref.point, 0))
            self.assert_simple_c1(decode_path(path_data(glyph.path)))
            if mode == "open":
                self.assertIsNotNone(glyph.open_slot)
            else:
                self.assertIsNotNone(glyph.cutout)
                self.assert_tangent_cutout(glyph, decode_path(path_data(glyph.cutout.path)))

    def test_direction_changes_snap_even_with_identical_base_circles(self):
        # Both traversals use the same sites and radii for this sparse sample.
        cw, ccw = (generate(two_step_grid(snap_type="center", max_r_percent=25), 2.5, .9, 238, d) for d in ("cw", "ccw"))
        # Compare the original pegs before direction-dependent turn corrections.
        self.assertEqual(set(cw.grid_snaps), set(ccw.grid_snaps))
        self.assertNotEqual(cw.line_snap.point, ccw.line_snap.point)
        self.assertTrue(cw.line_snap.axial and ccw.line_snap.axial)

    def test_all_six_sizes_can_appear_on_one_outline(self):
        grid = golden_grid(kind="triangle")
        glyph = generate(grid, 24, .62, 2)
        ring = decode_path(path_data(glyph.path))
        self.assert_simple_c1(ring)
        self.assertEqual({s.circle.radius for s in ring if isinstance(s, Arc)}, set(grid.radii))

    def test_svg_preserves_generated_winding_and_contacts(self):
        for grid, seed, prob in ((Grid(), 15, .38), (Grid(kind="triangle"), 9, .38),
                                 (Grid(2, 2), 0, 0)):
            for direction, turn in (("cw", CW), ("ccw", CCW)):
                glyph = generate(grid, 100, prob, seed, direction)
                self.assertEqual(glyph.outer_turn, turn)
                root = ET.fromstring(render_svg(glyph, seed, guides=True))
                self.assertEqual(root.find("{*}metadata").get("rotationDirection"), direction)
                data = root.find(".//{*}path").get("d")
                paths = [glyph.path] + ([glyph.cutout.path] if glyph.cutout else [])
                self.assertEqual(data, " ".join(map(path_data, paths)))
                for part, sign in zip(data.split("M ")[1:], (turn, -turn)):
                    ring = decode_path("M " + part)
                    self.assert_simple_c1(ring)
                    rotation = sum(s.turn * s.span for s in ring if isinstance(s, Arc))
                    self.assertAlmostEqual(rotation, sign * math.tau)

    def test_repairs_closing_arc_without_moving_snaps(self):
        grid = two_step_grid(12, 12, r_type="grid-perfect", snap_type="center", max_r_percent=23)
        seed = 7
        glyph = generate(grid, 24, .40, seed, "cw")
        self.assertIn(1, glyph.supplements)
        a, e, c, b = glyph.pegs[:4]
        self.assertEqual(a.center, Vec(198, 0))
        self.assertEqual(a.radius, e.radius)
        self.assertAlmostEqual((e.center-a.center).length(), .38 * (b.center-a.center).length())
        self.assertNotAlmostEqual((e.center-a.center).length(), .38 * (c.center-a.center).length())
        self.assertEqual(len(glyph.line_snaps), 3)
        for ref in glyph.line_snaps:
            axis = glyph.pegs[ref.end].center - glyph.pegs[ref.start].center
            self.assertAlmostEqual((ref.point - glyph.pegs[ref.start].center).cross(axis.unit()), 0)
            self.assertTrue(glyph.arc(ref.target).contains_angle(ref.point, 0))
        self.assertAlmostEqual(glyph.path[-1].span, math.pi)
        svg = ET.fromstring(render_svg(glyph, seed, guides=True))
        outer = decode_path(svg.find(".//{*}path").get("d").split(" Z")[0] + " Z")
        self.assert_simple_c1(outer)
        self.assertAlmostEqual(outer[-2].span + outer[-1].span, glyph.path[-1].span)

    def test_no_unpaired_convex_returns_after_all_placement_steps(self):
        for grid, seed, prob in [(consecutive_grid(17, 17, kind="triangle", r_ratio_type="prime",
                                      snap_type="center", max_r_percent=25), 107, .24),
                                 (consecutive_grid(12, 12), 64, 1), (consecutive_grid(12, 12, r_type="grid-perfect", snap_type="center"), 63, .4),
                                 (consecutive_grid(), 39, .4), (consecutive_grid(2, 2), 1, 0)]:
            for direction in ("cw", "ccw"):
                glyph = generate(grid, 100, prob, seed, direction)
                if prob:
                    self.assertTrue(glyph.line_snaps)
                self.assert_simple_c1(glyph.path)
                for i, peg in enumerate(glyph.pegs):
                    arc = glyph.arc(i)
                    if arc.turn == glyph.outer_turn and contains_point(glyph.path, peg.center):
                        self.assertLessEqual(arc.span, math.pi + 1e-10)
                        if arc.span >= math.pi - 1e-10:
                            following = glyph.arc(i+1)
                            self.assertEqual(following.turn, glyph.outer_turn)
                            self.assertEqual(following.circle.radius, peg.radius)

    def test_center_line_supplements_and_half_turn_fallback(self):
        for kind, direction, seed in (("square", "ccw", 3), ("triangle", "cw", 1)):
            with self.subTest(kind=kind):
                grid = Grid(kind=kind, supplement_snap_type="center-line")
                glyph = generate(grid, 15, .62, seed, direction)
                self.assertTrue(glyph.resized_pegs)
                self.assertEqual(len(glyph.supplements), len(glyph.supplement_targets))
                placements = set()
                for k, j in zip(glyph.supplements, glyph.supplement_targets):
                    self.assertEqual(j, (k + 1) % len(glyph.pegs))
                    a, e, c = glyph.pegs[k-1], glyph.pegs[k], glyph.pegs[j]
                    ac, ae = c.center - a.center, e.center - a.center
                    self.assertEqual(a.radius, e.radius)
                    self.assertAlmostEqual(ae.length(), .38 * ac.length())
                    arc = glyph.arc(k-1)
                    incoming = arc.tangent(arc.start)
                    self.assertLessEqual(arc.span, math.pi + 1e-10)
                    # A negative signed cross product puts AC beyond a half-turn.
                    if arc.turn * incoming.cross(ac) < 0:
                        placements.add("fallback")
                        self.assertAlmostEqual(arc.span, math.pi)
                        self.assertLess((ae.unit() + incoming).length(), 1e-10)
                    else:
                        placements.add("on-line")
                        self.assertEqual(e.center, a.center + ac * .38)
                self.assertEqual(placements, {"on-line", "fallback"})
                self.assert_simple_c1(decode_path(path_data(glyph.path)))

    def test_center_line_supplement_at_closing_edge(self):
        grid = Grid(supplement_snap_type="center-line")
        glyph = generate(grid, 15, .62, 10)
        self.assertEqual(glyph.supplement_targets, (0,))
        a, e = glyph.pegs[-2:]
        self.assertAlmostEqual((e.center-a.center).length(), .38 * (glyph.pegs[0].center-a.center).length())
        self.assert_simple_c1(glyph.path)
        with self.assertRaisesRegex(ValueError, "supplement snap type"):
            Grid(supplement_snap_type="unknown")

    def test_turn_correction_reduces_both_radii_and_keeps_distance(self):
        grid = consecutive_grid(17, 17, kind="triangle", r_ratio_type="prime", snap_type="center", max_r_percent=25)
        base = generate(grid, 38.2, 0, 23, "cw")
        glyph = generate(grid, 38.2, .24, 23, "cw")
        self.assertEqual(glyph.supplements, (12, 2))
        a, e, c, b = glyph.pegs[1:5]
        original = base.pegs[glyph.foundation.index(1)]
        delta = b.center - a.center
        self.assertEqual(original.center, a.center)
        self.assertEqual(grid.radii.index(a.radius), grid.radii.index(original.radius) - 1)
        self.assertEqual(e.radius, a.radius)
        self.assertAlmostEqual((e.center - a.center).length(), .38 * delta.length())
        self.assertGreater(abs((e.center - a.center).cross(delta.unit())), 1)
        self.assertLess((glyph.edge(0).tangent(glyph.edge(0).end)
                         + glyph.edge(1).tangent(glyph.edge(1).start)).length(), 1e-10)
        self.assertGreater((c.center - e.center).length(), e.radius + c.radius)
        self.assertEqual(glyph.turns[1:4], [CW, CW, CCW])
        self.assertAlmostEqual(glyph.arc(1).span, math.pi)
        self.assertEqual(len(glyph.line_snaps), 3)
        self.assert_simple_c1(decode_path(path_data(glyph.path)))

    def test_return_retries_each_smaller_level_without_shortening_ae(self):
        grid = consecutive_grid(17, 17, kind="triangle", r_ratio_type="prime", max_r_percent=25)
        with patch("gen_xylemical_svg.layout._insert", wraps=_insert) as insert:
            glyph = generate(grid, 38.2, .24, 22, "cw")
        k, = glyph.supplements
        a, e, _, b = glyph.pegs[k-1:k+3]
        self.assertIn(k+1, [ref.target for ref in glyph.line_snaps])
        attempts = [(call.kwargs["anchor"], call.args[2][0]) for call in insert.call_args_list
                    if call.kwargs.get("anchor") and call.kwargs["anchor"].center == a.center]
        self.assertEqual([anchor.radius for anchor, _ in attempts], list(reversed(grid.radii[-3:])))
        for anchor, trial in attempts:
            self.assertEqual(anchor.radius, trial.radius)
            self.assertAlmostEqual((trial.center-a.center).length(), .38 * (b.center-a.center).length())
        self.assertEqual(attempts[-1], (a, e))
        self.assertAlmostEqual(glyph.arc(k-1).span, math.pi)
        self.assert_simple_c1(glyph.path)

    def test_excess_sweep_becomes_exact_half_turn(self):
        glyph = generate(two_step_grid(15, 22, r_type="area-equivalence", max_r_percent=22), 38.2, .4, 23, "cw")
        # Also exercise the seam, where the arc on peg 0 is the last segment.
        self.assertIn(1, glyph.supplements)
        for k, j in zip(glyph.supplements, glyph.supplement_targets):
            a, e = glyph.pegs[k-1:k+1]
            b = glyph.pegs[j]
            arc = glyph.arc(k-1)
            incoming = arc.tangent(arc.start)
            self.assertEqual(a.radius, e.radius)
            self.assertAlmostEqual((e.center-a.center).length(), .38 * (b.center-a.center).length())
            self.assertAlmostEqual(arc.span, math.pi, places=10)
            self.assertLess(((e.center - a.center).unit() + incoming).length(), 1e-10)
        self.assertAlmostEqual(glyph.path[-1].span, math.pi, places=10)
        self.assert_simple_c1(decode_path(path_data(glyph.path)))

    def assert_bump(self, glyph):
        i = glyph.extension.first
        e, d, f = (glyph.arc(j) for j in range(i, i+3))
        a = glyph.pegs[i - 1]
        self.assertGreaterEqual((a.center - d.circle.center).length(), a.radius + d.circle.radius)
        self.assertGreater(e.circle.radius, d.circle.radius)
        self.assertGreater(d.circle.radius, f.circle.radius)
        ref = next(ref for ref in glyph.line_snaps if ref.target == i + 2)
        self.assertTrue(f.contains_angle(ref.point, 0))
        self.assertEqual([e.turn, d.turn, f.turn],
                         [-glyph.outer_turn, glyph.outer_turn, -glyph.outer_turn])
        axis = (glyph.pegs[ref.end].center - glyph.pegs[ref.start].center).unit()
        incoming = glyph.edge(i-1)
        self.assertAlmostEqual(incoming.tangent(incoming.start).cross(axis), 0)
        self.assertIs(glyph.path[glyph.arc_index(i) + 1], d)
        self.assertEqual(e.end, d.start)
        self.assertAlmostEqual((e.circle.center - d.circle.center).length(),
                               e.circle.radius + d.circle.radius)
        self.assertLess((e.tangent(e.end) - d.tangent(d.start)).length(), 1e-8)
        self.assertEqual(glyph.edge(i+1), Line(d.end, f.start))

    def test_bump_tip_can_touch_the_preceding_circle_without_penetrating(self):
        for direction in ("cw", "ccw"):
            glyph = generate(axial_grid(), 15, .62, 1, direction, bump_prob=1, slot_prob=0)
            self.assert_bump(glyph)
            i = glyph.extension.first
            a, d = glyph.pegs[i - 1], glyph.pegs[i + 1]
            self.assertAlmostEqual((a.center - d.center).length(), a.radius + d.radius, places=10)
            self.assert_simple_c1(decode_path(path_data(glyph.path)))

    def test_bump_fits_at_shortest_approach_in_both_directions(self):
        grid = two_step_grid(max_r_percent=25)
        for direction, seed in (("cw", 28), ("ccw", 9), ("ccw", 27)):
            with self.subTest(direction=direction, seed=seed):
                base = generate(grid, 24, .62, seed, direction, bump_prob=0, slot_prob=0)
                glyph = generate(grid, 24, .62, seed, direction, bump_prob=1, slot_prob=0)
                self.assertIsNone(base.extension)
                self.assertIsNotNone(glyph.extension)
                self.assertEqual(glyph.outer_turn, CW if direction == "cw" else CCW)
                i = glyph.extension.first
                # The bump can replace the approach that would otherwise receive D.
                def original_pegs(layout):
                    added = {r.alignment for r in layout.line_snaps}
                    if layout.extension:
                        added.update((i, i + 1))
                    return [peg for j, peg in enumerate(layout.pegs) if j not in added]

                self.assertEqual(original_pegs(glyph), original_pegs(base))
                approach = glyph.edge(i - 1)
                a, d = glyph.pegs[i - 1], glyph.pegs[i + 1]
                if seed == 27:
                    self.assertAlmostEqual((approach.end - approach.start).length(), grid.step / 2)
                else:
                    self.assertAlmostEqual((a.center - d.center).length(), a.radius + d.radius)
                self.assert_bump(glyph)
                self.assert_simple_c1(decode_path(path_data(glyph.path)))

    def test_bump_reuses_stage_two_snap_with_two_free_pegs(self):
        seed = 9
        base = generate(two_step_grid(max_r_percent=25), 6, .62, seed, bump_prob=0, slot_prob=0)
        short = generate(two_step_grid(max_r_percent=25), 5.5, .62, seed, bump_prob=1, slot_prob=0)
        glyph = generate(two_step_grid(max_r_percent=25), 6, .62, seed, bump_prob=1, slot_prob=0)
        self.assertIsNone(short.extension)
        self.assertIsNotNone(glyph.extension)
        self.assert_bump(glyph)
        i = glyph.extension.first
        # Without the bump, a spare peg can align a notch instead.
        added = {r.alignment for r in base.line_snaps}
        self.assertEqual(glyph.pegs[:i] + glyph.pegs[i+2:],
                         [p for k, p in enumerate(base.pegs) if k not in added])
        self.assertIn(glyph.pegs[i+2], [base.pegs[s.target] for s in base.line_snaps])
        self.assertEqual([s.point for s in glyph.line_snaps], [s.point for s in base.line_snaps])
        self.assert_simple_c1(glyph.path)
        root = ET.fromstring(render_svg(glyph, seed, guides=True))
        self.assertEqual(int(root.find("{*}metadata").get("bumpSnap")), i+2)
        contact = root.find(".//*[@id='bump-contact']")
        point = Vec(float(contact.get("cx")), float(contact.get("cy")))
        self.assertEqual(point, glyph.arc(i).end)
        decoded = decode_path(root.find(".//{*}path").get("d"))
        self.assert_simple_c1(decoded)
        k = next(k for k, seg in enumerate(decoded) if seg.start == point)
        self.assertIsInstance(decoded[k-1], Arc)
        self.assertIsInstance(decoded[k], Arc)
        self.assertEqual(decoded[k-1].turn, -decoded[k].turn)

    def test_open_slot_preserves_bump_after_index_shift(self):
        glyph = generate(two_step_grid(slot_type="open", max_r_percent=25), 24, .62, 26, slot_prob=1, bump_prob=1)
        self.assertLess(glyph.open_slot.first, glyph.extension.first)
        self.assert_bump(glyph)
        self.assert_simple_c1(decode_path(path_data(glyph.path)))

    def test_extensions_and_counters_in_svg(self):
        features = set()
        for kind in ("square", "triangle"):
            for seed in range(12):
                glyph = generate(Grid(kind=kind), 38.2, .4, seed)
                if glyph.extension:
                    features.add(glyph.extension.kind)
                    i = glyph.extension.first
                    self.assertTrue(all(j not in glyph.foundation for j in range(i, i + 3)))
                    self.assert_bump(glyph)
                root = ET.fromstring(render_svg(glyph, seed))
                data = root.find(".//{*}path").get("d")
                loops = [decode_path("M " + part) for part in data.split("M ")[1:]]
                self.assertEqual(len(loops), 2 if glyph.cutout else 1)
                for loop in loops:
                    self.assert_simple_c1(loop)
                if not glyph.cutout:
                    continue
                features.add("cutout")
                outer, inner = loops
                self.assertTrue(strictly_encloses(outer, inner, 1e-9))
                turns = [sum(s.turn * s.span for s in loop if isinstance(s, Arc)) for loop in loops]
                self.assertAlmostEqual(sum(turns), 0)
                self.assert_tangent_cutout(glyph, inner)
        self.assertEqual(features, {"bump", "cutout"})

    def test_diameter_radius_neighbors(self):
        radii = (1, 2, 3, 4, 5)
        # Diameter 6 is equal to the cap radius, so the base radius is 2.
        trials = [_bridge_radius_candidates(radii, 6, Random(seed)) for seed in range(20)]
        self.assertTrue(all(sorted(trial) == [1, 2, 3] for trial in trials))
        self.assertEqual({trial[0] for trial in trials}, {1, 2, 3})
        self.assertEqual(sorted(_bridge_radius_candidates(radii, 3, Random(0))), [1, 2])
        self.assertEqual(_bridge_radius_candidates(radii, 2, Random(0)), [])

    def diameter_depth(self, grid, slot, cap_radius):
        radii = grid.bridge_radii
        base = max(i for i, r in enumerate(radii) if 2 * r < cap_radius)
        self.assertLessEqual(abs(radii.index(slot.bridge_radius) - base), 1)
        diameter = 2 * slot.bridge_radius
        normal = slot.perpendicular.tangent(slot.perpendicular.start)
        self.assertAlmostEqual((slot.contact - slot.perpendicular.start).dot(normal), diameter)
        return diameter + cap_radius

    def test_diameter_closed_slot(self):
        for kind, direction in product(("square", "triangle"), ("cw", "ccw")):
            grid = golden_grid(kind=kind, slot_snap_type="diameter")
            glyph = generate(grid, 24, .62, 1, direction, slot_prob=1)
            self.assertIsNotNone(glyph.cutout)
            self.assert_tangent_cutout(glyph, decode_path(path_data(glyph.cutout.path)))

    def test_open_slot_geometry(self):
        angles = set()
        for kind, mode, direction in product(("square", "triangle"), SLOT_SNAP_TYPES,
                                             ("cw", "ccw")):
            grid = two_step_grid(kind=kind, slot_type="open", slot_snap_type=mode)
            fitted = 0
            for seed in (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 12, 18, 24):
                glyph = generate(grid, 24, .62, seed, direction, slot_prob=1)
                self.assertIsNone(glyph.cutout)
                slot = glyph.open_slot
                if not slot:
                    continue
                fitted += 1
                for ref in glyph.line_snaps:
                    self.assertLess(glyph.arc(ref.target).circle.radius,
                                    glyph.arc(ref.target + 1).circle.radius)
                self.assert_simple_c1(glyph.path)
                svg = ET.fromstring(render_svg(glyph, seed, guides=True))
                ring = decode_path(svg.find(".//{*}path").get("d"))
                self.assert_simple_c1(ring)
                k = slot.first
                start = glyph.arc_index(k) - 1
                before, *pieces, after = glyph.path[start:start+7]
                forward = slot.perpendicular.start == slot.reference.start
                if not forward:
                    pieces.reverse()
                bridge, near, cap, far, bend = pieces
                retained, diagonal = (before, after) if forward else (after, before)
                outer = CW if direction == "cw" else CCW
                self.assertEqual([arc.turn for arc in (bridge, cap, bend)], [outer, -outer, -outer])
                self.assertAlmostEqual(bridge.span, math.pi)
                self.assertAlmostEqual(cap.span, math.pi)
                source_level = grid.radii.index(glyph.pegs[slot.radius_source].radius)
                self.assertGreater(source_level, 0)
                self.assertEqual(bend.circle.radius, grid.radii[source_level - 1])
                self.assertGreater(bend.circle.radius, max(cap.circle.radius, bridge.circle.radius))
                indices = [slot.inner_bend, slot.cap, slot.outer_bend]
                self.assertEqual(indices, list(slot.indices)[::1 if forward else -1])
                meta = svg.find("{*}metadata")
                self.assertEqual(int(meta.get("slotCap")), slot.cap)
                self.assertEqual(int(meta.get("slotTarget")), slot.target)
                self.assertNotIn("slotExitFillet", meta.attrib)
                self.assertIsNone(svg.find(".//*[@id='slot-exit-fillet']"))
                for where, index, inside in (("Inner", slot.inner_bend, True),
                                             ("Outer", slot.outer_bend, False)):
                    peg = glyph.pegs[index]
                    self.assertEqual(contains_point(ring, peg.center), inside)
                    self.assertEqual(int(meta.get(f"slot{where}Bend")), index)
                    marker = svg.find(f".//*[@id='slot-{where.lower()}-bend']")
                    self.assertEqual(float(marker.get("r")), peg.radius)
                ref = slot.reference
                u = ref.tangent(ref.start)
                normal = u.perp() * outer
                self.assertAlmostEqual(u.dot(retained.tangent(retained.start)), 1)
                fixed = retained.start if forward else retained.end
                self.assertLess((fixed - slot.perpendicular.start).length(), 1e-8)
                self.assertEqual(slot.mouth, Line(before.end, ref.end) if forward
                                 else Line(ref.start, after.start))
                self.assertFalse(contains_point(ring, cap.circle.center))

                # The outgoing line is shared by the bend and the existing far peg.
                self.assertEqual(slot.target, slot.anchors[1 if forward else 0])
                target_peg = glyph.pegs[slot.target]
                contact = diagonal.end if forward else diagonal.start
                radial = contact - target_peg.center
                self.assertAlmostEqual(radial.length(), target_peg.radius)
                along = u if forward else u * -1
                outward = diagonal.tangent(diagonal.start) * (1 if forward else -1)
                self.assertAlmostEqual(radial.dot(outward), 0)
                self.assertLess(normal.dot(outward), 0)
                interior = math.acos(-along.dot(outward))
                self.assertAlmostEqual(interior, math.pi - bend.span)
                self.assertAlmostEqual(float(meta.get("slotAngle")), math.degrees(interior))
                angles.add(round(interior, 6))
                self.assertAlmostEqual(near.tangent(near.start).dot(u), -1)
                self.assertAlmostEqual(far.tangent(far.start).dot(u), 1)
                gap = (near.start - ref.start).dot(normal)
                self.assertAlmostEqual(bridge.circle.radius * 2, gap)
                self.assertAlmostEqual((bridge.circle.center - ref.start).dot(normal), gap / 2)
                self.assertAlmostEqual((far.start - near.start).dot(normal), 2 * cap.circle.radius)
                throat = abs((diagonal.start - bridge.circle.center).cross(outward))
                self.assertAlmostEqual(throat - bridge.circle.radius, 2 * cap.circle.radius)
                spacing = ((bridge.circle.center - cap.circle.center).dot(along)
                           + math.tan(bend.span / 2) * (cap.circle.radius + bridge.circle.radius))
                self.assertIn(round(spacing / (ref.end - ref.start).length(), 9), (.38, .24))
                i, j = slot.anchors
                self.assertEqual(j, (i + 4) % len(glyph.pegs))
                self.assertIn(slot.radius_source, (i, j))
                self.assertIn(slot.perpendicular.start, (ref.start, ref.end))
                depth = glyph.pegs[slot.radius_source].radius
                if mode == "diameter":
                    self.assertEqual(bridge.circle.radius, slot.bridge_radius)
                    depth = self.diameter_depth(grid, slot, cap.circle.radius)
                target = slot.perpendicular.start + normal * depth
                self.assertLess((target - slot.perpendicular.end).length(), 1e-8)
                tip = target + normal * cap.circle.radius if mode == "corner" else target
                self.assertLess((tip - slot.tip).length(), 1e-8)
                self.assertTrue(any((s.end - tip).length() < 1e-7 for s in ring))
                self.assertTrue(set(slot.indices).isdisjoint(glyph.foundation))
                self.assertEqual([glyph.pegs[i].center for i in glyph.foundation],
                                 [peg.center for peg, _ in glyph.grid_snaps])
                if glyph.extension:
                    b = glyph.extension.first
                    self.assertEqual(glyph.turns[b:b+3], [-outer, outer, -outer])
                    self.assert_bump(glyph)
            self.assertGreater(fitted, 0)
        self.assertGreater(len(angles), 1)

    def test_open_slot_bend_uses_depth_source_when_target_radius_differs(self):
        for series, mode, seed, source, expected in (
                ("golden", "tip", 11, 1.272 ** 8, 1.272 ** 7),
                ("supergolden", "tip", 44, 1.2106 ** 10, 1.2106 ** 9),
                ("natural", "tip", 34, 5, 4),
                ("prime", "tip", 34, 5, 3)):
            with self.subTest(series=series):
                make_grid = two_step_grid if series in ("golden", "supergolden") else consecutive_grid
                grid = make_grid(slot_type="open", slot_snap_type=mode, r_ratio_type=series,
                                 snap_type="vertical-edge", max_r_percent=25)
                glyph = generate(grid, 24, .62, seed, slot_prob=1, bump_prob=0)
                slot = glyph.open_slot
                self.assertIsNotNone(slot)
                self.assertEqual(glyph.pegs[slot.radius_source].radius, source * grid.radius)
                self.assertNotEqual(glyph.pegs[slot.target].radius, source * grid.radius)
                self.assertEqual(glyph.pegs[slot.outer_bend].radius, expected * grid.radius)

    def test_open_slot_preserves_tip_and_center_spacing_at_seam(self):
        grid = two_step_grid(20, 10, slot_type="open", slot_snap_type="tip", max_r_percent=25)
        seed = 171
        closed = generate(two_step_grid(20, 10, slot_snap_type="tip", max_r_percent=25),
                          4.5, .36, seed, slot_prob=1, bump_prob=0).cutout
        # Keep the same sites for the comparison before and after insertion.
        base = generate(grid, 4.5, .36, seed, slot_prob=0, bump_prob=0)
        short = generate(grid, 4, .36, seed, slot_prob=1, bump_prob=0)
        full = generate(grid, 4.5, .36, seed, slot_prob=1, bump_prob=0)
        self.assertIsNone(short.open_slot)
        self.assertEqual(len(full.pegs), 9)
        slot = full.open_slot
        self.assertEqual(slot.tip, closed.tip)
        self.assertEqual({slot.axis.start, slot.axis.end}, {p.center for p in closed.pegs})
        self.assertEqual(slot.reference, base.path[-2])
        self.assertEqual(slot.anchors[1], 0)
        cap = full.pegs[slot.cap]
        bend = full.pegs[slot.outer_bend]
        spacing = (closed.pegs[1].center - closed.pegs[0].center).length()
        turn = full.arc(slot.outer_bend).span
        along = slot.reference.tangent(slot.reference.start)
        self.assertAlmostEqual((bend.center - cap.center).dot(along),
                               spacing + math.tan(turn / 2) * (cap.radius - bend.radius))
        self.assertEqual(full.pegs[:6], base.pegs)
        self.assertEqual(slot.target, 0)
        self.assertEqual(full.path[-2], common_tangent(bend, base.pegs[0], -full.outer_turn,
                                                       base.turns[0]))

    def test_open_slot_limits_and_random_choice(self):
        grid = Grid(slot_type="open")
        for density, prob, chance in ((24, 0, 1), (24, .62, 0), (3, 1, 1)):
            glyph = generate(grid, density, prob, 5, slot_prob=chance)
            self.assertIsNone(glyph.open_slot)
            self.assertIsNone(glyph.cutout)
        seen = set()
        for seed in range(24):
            glyph = generate(two_step_grid(slot_type="random"), 24, .62, seed, slot_prob=1)
            self.assertFalse(glyph.open_slot and glyph.cutout)
            if glyph.open_slot or glyph.cutout:
                seen.add("open" if glyph.open_slot else "closed")
        self.assertEqual(seen, {"open", "closed"})

    def assert_tangent_cutout(self, layout, inner):
        hole = layout.cutout
        i, j = hole.anchors
        self.assertEqual(j, (i + 1) % len(layout.pegs))
        self.assertNotIn({i, j}, [{ref.start, ref.end} for ref in layout.line_snaps])
        tangent = layout.edge(i)
        u = tangent.tangent(tangent.start)
        length = (tangent.end - tangent.start).length()
        winding = sum(arc.span * arc.turn for arc in layout.path if isinstance(arc, Arc))
        inward = u.perp() * (CW if winding > 0 else CCW)
        self.assertIn(hole.radius_source, (i, j))
        offset = layout.pegs[hole.radius_source].radius
        if layout.grid.slot_snap_type == "diameter":
            offset = self.diameter_depth(layout.grid, hole, hole.pegs[0].radius)
        origin = hole.perpendicular.start
        self.assertIn(origin, (tangent.start, tangent.end))
        target = origin + inward * offset
        self.assertLess((hole.perpendicular.end - target).length(), 1e-8)
        snap_corner = layout.grid.slot_snap_type == "corner"
        c, d = hole.pegs
        self.assertEqual(c.radius, d.radius)
        self.assertIn(round((d.center - c.center).dot(u) / length, 10), (.38, .24))
        low = c.center - u * c.radius
        high = d.center + u * d.radius
        tip = low if origin == tangent.start else high
        self.assertLess((hole.tip - tip).length(), 1e-8)
        side = min((s for s in inner if isinstance(s, Line)),
                   key=lambda line: (line.start - origin).dot(inward))
        contact = min((side.start, side.end), key=lambda p: (p - target).length())
        self.assertLess((contact - hole.contact).length(), 1e-8)
        self.assertGreaterEqual((low - tangent.start).dot(u), -1e-8)
        self.assertLessEqual((high - tangent.end).dot(u), 1e-8)
        self.assertAlmostEqual((tip - target).dot(u), 0)
        if snap_corner:
            self.assertAlmostEqual((contact - target).length(), c.radius)
            self.assertAlmostEqual((contact - target).dot(tip - target), 0)
            self.assertAlmostEqual((tip - target).dot(inward), c.radius)
            self.assertAlmostEqual((target - side.start).cross(side.tangent(side.start)), 0)
        else:
            near = c if origin == tangent.start else d
            along = u if origin == tangent.start else u * -1
            self.assertEqual(hole.tip, hole.perpendicular.end)
            self.assertLess((tip - target).length(), 1e-8)
            self.assertLess((near.center - target - along * near.radius).length(), 1e-8)
        # The two semicircles are split at their tips when serialized.
        self.assertTrue(any(isinstance(s, Arc) and (s.end-tip).length() < 1e-8 for s in inner))
        mean = sum(layout.pegs[k].radius for k in layout.foundation) / len(layout.foundation)
        for peg in hole.pegs:
            self.assertLessEqual(peg.radius, mean)
            self.assertAlmostEqual((peg.center - tangent.start).dot(inward), offset + (peg.radius if snap_corner else 0))
            self.assertTrue(contains_point(layout.path, peg.center))
            self.assertTrue(contains_point(inner, peg.center))
        for ref in layout.line_snaps:
            edge = Line(layout.pegs[ref.start].center, layout.pegs[ref.end].center)
            if abs(u.cross(edge.tangent(edge.start))) < 1e-9:
                self.assertFalse(intersects(edge, Line(low, high), 1e-9))

    def test_cutout_uses_tangent_length_both_endpoints_and_windings(self):
        pegs = [Circle(Vec(0, 0), 50), Circle(Vec(270, 90), 80)]
        for turn, mode in product((CW, CCW), ("corner", "tip")):
            endpoints, sources, ratios = set(), set(), set()
            for seed in range(24):
                layout = Layout(golden_grid(slot_snap_type=mode), pegs, build_ring(pegs, [turn, turn]))
                hole = layout.cutout = _cutout(layout, Random(seed))
                self.assertIsNotNone(hole)
                self.assert_tangent_cutout(layout, decode_path(path_data(hole.path)))
                tangent = layout.edge(hole.anchors[0])
                endpoints.add(hole.perpendicular.start == tangent.start)
                sources.add(hole.radius_source)
                c, d = hole.pegs
                ratios.add(round((d.center-c.center).length()/(tangent.end-tangent.start).length(), 10))
            self.assertEqual(endpoints, {True, False})
            self.assertEqual(sources, {0, 1})
            self.assertEqual(ratios, {.38, .24})

    def test_anchor_rotates_with_the_cutout(self):
        for end, mode in product((Vec(300, 0), Vec(0, 300), Vec(180, 240)), ("corner", "tip")):
            with self.subTest(end=end, mode=mode):
                pegs = [Circle(Vec(0, 0), 60), Circle(end, 60)]
                layout = Layout(golden_grid(slot_snap_type=mode), pegs, build_ring(pegs, [CW, CW]))
                layout.cutout = _cutout(layout, Random(0))
                self.assertIsNotNone(layout.cutout)
                self.assert_tangent_cutout(layout, decode_path(path_data(layout.cutout.path)))

    def test_cutout_tangent_guides_and_metadata(self):
        seed = 2
        for kind in ("square", "triangle"):
            grid = golden_grid(kind=kind, snap_type="center", slot_snap_type="corner")
            glyph = generate(grid, 24, .38, seed, "cw", slot_prob=1, bump_prob=.4)
            hole = glyph.cutout
            self.assertIsNotNone(hole)
            root = ET.fromstring(render_svg(glyph, seed, guides=True))
            meta = root.find("{*}metadata")
            self.assertEqual((int(meta.get("cutoutStart")), int(meta.get("cutoutEnd"))), hole.anchors)
            self.assertEqual(int(meta.get("cutoutRadiusSource")), hole.radius_source)
            tangent = glyph.edge(hole.anchors[0])
            self.assertEqual(getattr(tangent, meta.get("cutoutEndpoint")), hole.perpendicular.start)
            self.assertEqual(meta.get("cutoutSnap"), "corner")
            self.assertEqual(Vec(float(meta.get("cutoutX")), float(meta.get("cutoutY"))),
                             hole.perpendicular.end)
            self.assertEqual(Vec(float(meta.get("cutoutTipX")), float(meta.get("cutoutTipY"))), hole.tip)
            corner = hole.perpendicular.end
            for name, edge in (("cutout-tangent", tangent), ("cutout-normal", hole.perpendicular),
                               ("cutout-side-extension", Line(corner, hole.contact)),
                               ("cutout-tip-line", Line(corner, hole.tip))):
                node = root.find(f".//*[@id='{name}']")
                points = [Vec(float(node.get("x"+k)), float(node.get("y"+k))) for k in ("1", "2")]
                self.assertEqual(points, [edge.start, edge.end])
            for name, point in (("cutout-tip", hole.tip), ("cutout-corner", corner)):
                marker = root.find(f".//*[@id='{name}']")
                self.assertEqual(Vec(float(marker.get("cx")), float(marker.get("cy"))), point)

    def test_tangent_too_short_for_cutout(self):
        pegs = [Circle(Vec(x, 0), 60) for x in (0, 8)]
        layout = Layout(Grid(), pegs, build_ring(pegs, [CW, CW]))
        self.assertIsNone(_cutout(layout, Random(0)))

    def test_feature_probability_limits(self):
        for name, value in product(("slot_prob", "bump_prob"), (-.01, 1.01, math.nan)):
            with self.assertRaises(ValueError):
                generate(Grid(), 24, .62, 15, **{name: value})
        for seed in (0, 6, 15):
            self.assertEqual(generate(Grid(), 24, .62, seed),
                             generate(Grid(), 24, .62, seed, slot_prob=.38, bump_prob=1))

    def test_convex_mode_and_nested_outlines(self):
        glyph = generate(Grid(), 38.2, 0, 4, slot_prob=1, bump_prob=1)
        self.assertIsNone(glyph.extension)
        self.assertIsNone(glyph.cutout)
        def capsule(y, r):
            return build_ring([Circle(Vec(0, y), r), Circle(Vec(6, y), r)], [CW, CW])
        outer = capsule(0, 2)
        self.assertTrue(strictly_encloses(outer, capsule(0, 1), 1e-9))
        for y in (1, 2, 5):
            self.assertFalse(strictly_encloses(outer, capsule(y, 1), 1e-9))

    def test_horizontal_supports_are_exposed_and_snapped(self):
        for kind, mode, snap_type, direction in product(
                ("square", "triangle"), ("regular", "nest"), SNAP_TYPES, ("cw", "ccw")):
            with self.subTest(kind=kind, mode=mode, snap_type=snap_type, direction=direction):
                grid = Grid(kind=kind, mode=mode, snap_type=snap_type, horizontal_pair="both")
                base = generate(grid, 15, 0, 1, direction)
                self.assert_simple_c1(base.path)
                self.assertGreaterEqual(len(base.pegs), 4)
                for sign in (-1, 1):
                    limit = max(sign * c.center.y + c.radius for c in base.pegs)
                    edges = [i for i in base.foundation
                             if abs(sign * base.edge(i).start.y - limit) < 1e-8
                             and abs(sign * base.edge(i).end.y - limit) < 1e-8]
                    self.assertEqual(len(edges), 1)
                    i = edges[0]
                    a, b = base.pegs[i], base.pegs[(i + 1) % len(base.pegs)]
                    self.assertEqual(a.radius, b.radius)
                    self.assertAlmostEqual(a.center.y, b.center.y)
                    self.assertGreaterEqual((a.center - b.center).length(), .38 * 12 * grid.pitch - 1e-9)
                anchors = {p for _, p in base.grid_snaps}
                self.assertEqual(len(anchors), len(base.pegs))
                if mode == "nest":
                    self.assertLessEqual(anchors, set(base.grid.nest.sites))
                    for block in base.grid.nest.blocks:
                        self.assertLessEqual(len(anchors.intersection(block)), 1)
                else:
                    self.assertLessEqual(anchors, {grid.point(i, j) for i in range(grid.cols)
                                                   for j in range(grid.rows)})
                for circle, anchor in base.grid_snaps:
                    self.assertIn(circle.radius, grid.foundation_radii)
                    delta = circle.center - anchor
                    if snap_type == "center":
                        self.assertEqual(circle.center, anchor)
                    else:
                        self.assertAlmostEqual(delta.length(), circle.radius)
                        self.assertEqual(delta.x * delta.y, 0)
                        if snap_type == "horizontal-edge":
                            self.assertEqual(delta.y, 0)
                        if snap_type == "vertical-edge":
                            self.assertEqual(delta.x, 0)

    def test_horizontal_pair_minimum_uses_the_full_grid_width(self):
        self.assertAlmostEqual(Grid().min_pair_distance, 82.08)
        for kind, mode, percent in product(("square", "triangle"), ("regular", "nest"), (38, 62.5)):
            with self.subTest(kind=kind, mode=mode, percent=percent):
                grid = Grid(17, 11, kind=kind, mode=mode, step=7.25, horizontal_pair="both",
                            pair_min_percent=percent)
                width = 16 * 7.25 * (math.sqrt(3) / 2 if kind == "triangle" else 1)
                self.assertAlmostEqual(grid.min_pair_distance, width * percent / 100)
                base = generate(grid, 15, 0, 0)
                self.assertEqual(len(base.paired_tangents), 2)
                for line in base.paired_tangents:
                    self.assertGreaterEqual((line.end - line.start).length(), width * percent / 100 - 1e-9)

        mixed = Grid(kind="triangle", mode="nest", snap_type="edge", horizontal_pair="both")
        self.assertEqual(len(generate(mixed, 15, 0, 4).paired_tangents), 2)
        for invalid in (-1, 100.1, math.inf, math.nan):
            with self.assertRaisesRegex(ValueError, "pair-min-percent"):
                Grid(pair_min_percent=invalid)

    def test_horizontal_pair_spacing_uses_centers_and_includes_threshold(self):
        for snap in ("center", "vertical-edge"):
            # A two-column frame spans only one step. No absolute floor remains.
            grid = Grid(2, 5, step=.3, snap_type=snap, horizontal_pair="top", pair_min_percent=100)
            line, = generate(grid, 100, 0, 0).paired_tangents
            self.assertAlmostEqual((line.end - line.start).length(), grid.step)

        # Left/right snaps can reach the full width from interior anchors.
        grid = Grid(6, 5, snap_type="horizontal-edge", horizontal_pair="top", pair_min_percent=100)
        base = generate(grid, 100, 0, 0)
        line, = base.paired_tangents
        i = next(i for i in base.foundation if base.edge(i) == line)
        anchors = [p for _, p in base.grid_snaps]
        self.assertLess(abs(anchors[i].x - anchors[(i + 1) % len(anchors)].x), 5 * grid.step)
        self.assertGreaterEqual((line.end - line.start).length(), 5 * grid.step)

        grid = Grid(horizontal_pair="both", pair_min_percent=0)
        base = generate(grid, 15, 0, 4)
        self.assertTrue(any((edge.end - edge.start).length() < 2 * grid.step for edge in base.paired_tangents))
        with self.assertRaisesRegex(ValueError, "100% of the grid width"):
            generate(Grid(kind="triangle", mode="nest", horizontal_pair="both", pair_min_percent=100),
                     15, 0, 4)

    def test_horizontal_pair_can_move_sites(self):
        grid = Grid(kind="triangle", mode="nest", nest_seed=41, horizontal_pair="top")
        base = generate(grid, 15, 0, 41)
        drawn = _sample_sites(grid, base.candidate_count, Random(41))
        self.assertTrue(set(p for _, p in base.grid_snaps).difference(drawn))
        self.assertEqual(base, generate(grid, 15, 0, 41))

    def test_stage_two_preserves_requested_tangents_across_insertions(self):
        for choice, sides in (("top", (-1,)), ("bottom", (1,)), ("both", (-1, 1))):
            for direction in ("cw", "ccw"):
                with self.subTest(choice=choice, direction=direction):
                    grid = Grid(horizontal_pair=choice)
                    # In CCW traversal seed 2 closes on the bottom tangent.
                    base = generate(grid, 15, 0, 2, direction)
                    result = generate(grid, 15, 1, 2, direction, slot_prob=0, bump_prob=0)
                    self.assertEqual(base.grid_snaps, result.grid_snaps)
                    self.assertTrue(result.line_snaps)
                    self.assert_simple_c1(result.path)
                    for side in sides:
                        limit = max(side * c.center.y + c.radius for c in base.pegs)
                        support, = [edge for edge in base.path if isinstance(edge, Line)
                                    and abs(side * edge.start.y - limit) < 1e-8
                                    and abs(side * edge.end.y - limit) < 1e-8]
                        self.assertIn(support, result.path)

    def test_stage_two_can_still_snap_on_the_unrequested_horizontal_edge(self):
        # Each seed happens to have a second horizontal edge. In either mode
        # seed 2 selects the bottom pair, leaving the top tangent available.
        for mode, seed, sign in (("top", 10, -1), ("bottom", 19, 1), ("either", 2, 1)):
            with self.subTest(mode=mode):
                grid = axial_grid(horizontal_pair=mode)
                base = generate(grid, 15, 0, seed)
                result = generate(grid, 15, 1, seed, slot_prob=0, bump_prob=0)
                free, protected = sorted((s for s in base.path if isinstance(s, Line)
                                          and s.start.y == s.end.y), key=lambda s: sign * s.start.y)
                self.assertIn(protected, result.path)
                self.assertNotIn(free, result.path)

    def test_snap_redirects_to_another_edge_on_the_same_center_line(self):
        for mode, seed, start, end in (("top", 0, 0, 7), ("bottom", 1, 1, 2),
                                       ("both", 0, 0, 7), ("either", 0, 0, 4)):
            with self.subTest(mode=mode):
                base = generate(axial_grid(horizontal_pair=mode), 15, 0, seed)
                unrestricted = _try_snap(replace(base, paired_tangents=()), start, end, Random(0))
                protected = _try_snap(base, start, end, Random(0))
                self.assertTrue(any(edge not in unrestricted.path for edge in base.paired_tangents))
                self.assertTrue(all(edge in protected.path for edge in base.paired_tangents))
                self.assertEqual(protected.construction, unrestricted.construction)
                self.assertNotEqual(protected.line_snap.target, unrestricted.line_snap.target)
                self.assert_simple_c1(protected.path)

    def test_blocked_return_retries_another_crossing_without_redrawing_pairs(self):
        # The first contact at (162, 162) would disturb a support.
        # A later contact on the same center line permits the correction.
        grid = axial_grid(horizontal_pair="both")
        with patch("gen_xylemical_svg.layout._draw_pairs", wraps=_draw_pairs) as draw:
            result = generate(grid, 15, 1, 70, bump_prob=0, slot_prob=0)
        draw.assert_called_once()
        snap, = result.line_snaps
        self.assertEqual(result.pegs[snap.start].center, Vec(216, 162))
        self.assertEqual(result.pegs[snap.end].center, Vec(0, 162))
        self.assertEqual(snap.point, Vec(54, 162))
        self.assertFalse(snap.axial)
        self.assertEqual(len(result.paired_tangents), 2)
        self.assertTrue(all(edge in result.path for edge in result.paired_tangents))
        self.assert_simple_c1(result.path)

    def test_horizontal_pair_small_samples_and_impossible_rows(self):
        base = generate(Grid(10, 10, horizontal_pair="either"), 2, 0, 0)
        self.assertEqual(len(base.pegs), 2)
        self.assertEqual(base.edge(0).start.y, base.edge(0).end.y)
        with self.assertRaisesRegex(ValueError, "four sampled"):
            generate(Grid(10, 10, horizontal_pair="both"), 3, 0, 0)
        with self.assertRaisesRegex(ValueError, "horizontal-pair top"):
            generate(Grid(2, 5, kind="triangle", horizontal_pair="top"), 100, 0, 0)
        with self.assertRaisesRegex(ValueError, "horizontal pair"):
            Grid(horizontal_pair="left")

    def test_nested_anchors_and_contour(self):
        for kind, mode in product(("square", "triangle"), SNAP_TYPES):
            grid = Grid(13, 14, kind=kind, mode="nest", snap_type=mode)
            layout = generate(grid, 24, 1, 0)
            sites = layout.grid.nest.sites
            blocks = layout.grid.nest.blocks
            self.assertEqual(layout.candidate_count, min(len(blocks), math.floor(.24 * len(sites) + .5)))
            anchors = {p for _, p in layout.grid_snaps}
            self.assertEqual(len(anchors), len(layout.grid_snaps))
            self.assertTrue(all(len(anchors.intersection(block)) <= 1 for block in blocks))
            for circle, anchor in layout.grid_snaps:
                self.assertIn(anchor, sites)
                if mode == "center":
                    self.assertEqual(circle.center, anchor)
                else:
                    self.assertAlmostEqual((circle.center - anchor).length(), circle.radius)
            if mode == "center":
                self.assertTrue(layout.line_snaps)
            for ref in layout.line_snaps:
                a, b = layout.pegs[ref.start].center, layout.pegs[ref.end].center
                self.assertAlmostEqual((ref.point - a).cross((b - a).unit()), 0)
                self.assertLess((ref.point - a).dot(ref.point - b), 0)
                self.assertTrue(layout.arc(ref.target).contains_angle(ref.point, 0))
            self.assert_simple_c1(decode_path(path_data(layout.path)))

    def test_small_radii_and_short_grid(self):
        for grid in (Grid(multiplier=0.0001), Grid(2, 2, multiplier=3),
                     Grid(24, 2, .001, "triangle", 3)):
            layout = generate(grid, 100, 1, 67)
            self.assert_simple_c1(decode_path(path_data(layout.path)))


class LayoutTests(unittest.TestCase):
    def test_square_nest_subdivisions_and_remainders(self):
        grid = Grid(13, 14, 1, mode="nest", nest_seed=1)
        sites = grid.nest.sites
        # Seed 1 inserts one column after the first block and two rows after the second.
        remainder = {grid.point(i, j) for i in range(13) for j in range(14) if i == 3 or j in (6, 7)}
        self.assertLessEqual(remainder, set(sites))
        self.assertIn((Vec(3, 6), Vec(3, 7)), grid.nest.blocks)
        sizes = set()
        total = len(remainder)
        for x, y in product((0, 4, 7, 10), (0, 3, 8, 11)):
            block = [p for p in sites if x <= p.x < x + 3 and y <= p.y < y + 3]
            self.assertIn(tuple(block), grid.nest.blocks)
            sizes.add(len(block))
            total += len(block)
            if len(block) == 1:
                self.assertEqual(block[0], Vec(x + 1, y + 1))
            else:
                self.assertNotIn(Vec(x + 1, y + 1), block)
                distance = min((a - b).length() for a, b in combinations(block, 2))
                self.assertAlmostEqual(distance, 1 if len(block) == 8 else 1.5)
        self.assertEqual(sizes, {1, 4, 8})
        self.assertEqual(total, len(sites))

    def test_dense_square_omits_centers_but_keeps_remainder_and_snap_axes(self):
        grid = Grid(13, 13, 1, mode="nest", nest_seed=1)
        with patch.object(Random, "choice", return_value=3):
            nest = grid.nest
        centers = {Vec(x, y) for x, y in product((1, 5, 8, 11), (1, 4, 8, 11))}
        self.assertEqual(set(nest.sites), {grid.point(i, j) for i, j in product(range(13), repeat=2)} - centers)
        self.assertIn(Vec(3, 6), nest.sites)
        self.assertEqual(grid.crossings(Vec(0, 1), Vec(2, 1)), [.5])

    def test_square_remainders_can_occupy_every_boundary(self):
        positions = set()
        for seed in range(64):
            # With one site per full block, only the remainder bands span the whole grid.
            with patch.object(Random, "choice", return_value=1):
                nest = Grid(13, 13, 1, mode="nest", nest_seed=seed).nest
            sites = set(nest.sites)
            cols = [i for i in range(13) if all(Vec(i, j) in sites for j in range(13))]
            rows = [j for j in range(13) if all(Vec(i, j) in sites for i in range(13))]
            self.assertEqual((len(cols), len(rows)), (1, 1))
            positions.add((cols[0], rows[0]))
        boundaries = {0, 3, 6, 9, 12}
        self.assertEqual({x for x, _ in positions}, boundaries)
        self.assertEqual({y for _, y in positions}, boundaries)
        self.assertTrue(any(x != y for x, y in positions))

    def test_square_remainders_share_one_draw_per_arm_and_center(self):
        # Seed 1 places the band starts at (3, 6), seed 0 touches the bottom,
        # and seed 5 puts the intersection in the top right corner.
        for dx, dy in product((1, 2), repeat=2):
            for seed, x, y in ((1, 3, 6), (0, 6, 12), (5, 12, 0)):
                with self.subTest(dx=dx, dy=dy, seed=seed):
                    grid = Grid(12 + dx, 12 + dy, 1, mode="nest", nest_seed=seed)
                    xs, ys = range(x, x + dx), range(y, y + dy)
                    regions = [
                        set(Vec(i, j) for i, j in product(a, b))
                        for a, b in ((xs, range(y)), (xs, range(y + dy, grid.rows)),
                                     (range(x), ys), (range(x + dx, grid.cols), ys), (xs, ys))
                        if a and b
                    ]
                    self.assertEqual(len(grid.nest.blocks), 16 + len(regions))
                    for region in regions:
                        self.assertIn(region, [set(block) for block in grid.nest.blocks])
                    for count in (10, len(grid.nest.sites)):
                        anchors = _sample_sites(grid, count, Random(seed))
                        for region in regions:
                            selected = region.intersection(anchors)
                            self.assertLessEqual(len(selected), 1)
                            if count == len(grid.nest.sites):
                                self.assertEqual(len(selected), 1)

    def test_square_single_remainder_band_has_one_draw(self):
        for size in (13, 14):
            for cols, rows in ((12, size), (size, 12)):
                grid = Grid(cols, rows, 1, mode="nest", nest_seed=1)
                band = {Vec(i, j) for i in range(cols) for j in range(rows)
                        if (3 <= i < 3 + cols % 3 or 6 <= j < 6 + rows % 3)}
                self.assertEqual(len(grid.nest.blocks), 17)
                self.assertIn(band, [set(block) for block in grid.nest.blocks])
                anchors = _sample_sites(grid, len(grid.nest.sites), Random(1))
                self.assertEqual(len(band.intersection(anchors)), 1)

    def test_triangle_nest_parents_share_edges_and_alternate(self):
        parents = list(_parents(18, 18))
        up, down = set(), set()
        for parent in parents:
            vertices = [parent.apex, parent.point(4, 0), parent.point(0, 4)]
            for a, b in combinations(vertices, 2):
                self.assertAlmostEqual((a - b).length(), 4)
                edge = frozenset((round(p.x, 8), round(p.y, 8)) for p in (a, b))
                edges = up if parent.direction == 1 else down
                self.assertNotIn(edge, edges)
                edges.add(edge)
        self.assertTrue(up and down)
        for edge in up ^ down:
            self.assertFalse(all(0 < x < 18 and 0 < y < 18 for x, y in edge))

    def test_triangle_nest_rows_spacing_and_centroids(self):
        for parent in _parents(9, 9):
            for n in (1, 2, 3):
                points = [p for _, _, p in parent.sites(n)]
                self.assertEqual(len(points), n * (n + 1) // 2)
                rows = sorted({round(p.y, 8) for p in points}, reverse=parent.direction < 0)
                self.assertEqual([sum(round(p.y, 8) == y for p in points) for y in rows],
                                 list(range(1, n + 1)))
                centroid = parent.point(4 / 3, 4 / 3)
                self.assertAlmostEqual(sum(p.x for p in points) / len(points), centroid.x)
                self.assertAlmostEqual(sum(p.y for p in points) / len(points), centroid.y)
                if n > 1:
                    distances = [(a - b).length() for a, b in combinations(points, 2)]
                    self.assertAlmostEqual(min(distances), 3 / n)

    def test_triangle_nest_rim_draws_and_interior_triangles(self):
        grid = Grid(12, 12, 1, "triangle", mode="nest")
        with patch.object(Random, "choice", return_value=3):
            nest = grid.nest
        # Four corner pools of 3, left/right of 10, top/bottom of 13,
        # and six interior triangles of 6. Each pool gets one draw at 100%.
        self.assertCountEqual([len(b) for b in nest.blocks], [3]*4 + [10]*2 + [13]*2 + [6]*6)
        sample = _sample_sites(grid, len(nest.sites), Random(0))
        self.assertEqual(len(sample), 14)
        for block in nest.blocks:
            self.assertEqual(len(set(block).intersection(sample)), 1)
        width, height = 11 * grid.pitch, 11.5
        for block in nest.blocks:
            reflected = {(round(width-p.x, 8), round(height-p.y, 8)) for p in block}
            self.assertIn(reflected, [{(round(p.x, 8), round(p.y, 8)) for p in b} for b in nest.blocks])

    def test_triangle_subdivisions_do_not_crowd_across_boundaries(self):
        for n in (1, 2, 3):
            with patch.object(Random, "choice", return_value=n):
                grid = Grid(13, 14, 1, "triangle", mode="nest")
                sites = grid.nest.sites
            self.assertEqual(len(sites), len(set(sites)))
            self.assertGreaterEqual(min((p-q).length() for p, q in combinations(sites, 2)), 1 - 1e-10)
            self.assertEqual(len(grid.nest.blocks), 14)
            for block in grid.nest.blocks[:6]:
                self.assertEqual(len(block), n * (n + 1) // 2)

    def test_nested_sites_and_local_axes_fit_grid(self):
        for kind, seed in product(("square", "triangle"), (0, 3, 5)):
            grid = Grid(13, 14, 1, kind, mode="nest", nest_seed=seed)
            sites = grid.nest.sites
            self.assertEqual(len(sites), len(set(sites)))
            self.assertTrue(all(grid.nest.blocks))
            self.assertGreaterEqual(min((a - b).length() for a, b in combinations(sites, 2)), 1 - 1e-10)
            bottom = 13.5 if kind == "triangle" else 13
            for p in sites:
                self.assertTrue(0 <= p.x <= 12 * grid.pitch and 0 <= p.y <= bottom)
            for line in grid.lines():
                delta = line.end - line.start
                self.assertGreater(delta.length(), 0)
                if kind == "triangle":
                    self.assertNotEqual(delta.x, 0)
                    if abs(delta.y) > 1e-10:
                        self.assertAlmostEqual(abs(delta.y / delta.x), math.sqrt(3))
                elif delta.x:
                    self.assertEqual(delta.y, 0)
                for p in (line.start, line.end):
                    self.assertTrue(0 <= p.x <= 12 * grid.pitch and 0 <= p.y <= bottom)
                self.assertTrue(any(abs((p - line.start).cross(delta)) < 1e-9
                                    and (p - line.start).dot(p - line.end) <= 1e-9 for p in sites))

    def test_stage_one_samples_at_most_one_site_per_parent_block(self):
        for kind, seed in product(("square", "triangle"), (0, 3, 5)):
            grid = Grid(13, 14, kind=kind, mode="nest", nest_seed=seed)
            sites = grid.nest.sites
            block_id = {p: i for i, block in enumerate(grid.nest.blocks) for p in block}
            blocks = set(block_id.values())
            for density in (1, 15, 100):
                with self.subTest(kind=kind, seed=seed, density=density):
                    count = max(2, math.floor(len(sites) * density / 100 + .5))
                    sample = _sample_sites(grid, count, Random(seed))
                    selected = {block_id[p] for p in sample}
                    self.assertEqual(len(sample), min(count, len(blocks)))
                    self.assertEqual(len(selected), len(sample))
                    if density == 100:
                        self.assertEqual(selected, blocks)
                    layout = generate(grid, density, 0, seed)
                    self.assertEqual(layout.candidate_count, len(sample))
                    self.assertLessEqual({p for _, p in layout.grid_snaps}, set(sample))

    def test_nest_seed_replay_and_small_grids(self):
        grid = Grid(mode="nest")
        a = generate(grid, 15, .62, 5)
        b = generate(grid, 100, 0, 5)
        self.assertEqual(a.grid.nest, b.grid.nest)
        self.assertEqual(b.candidate_count, len(b.grid.nest.blocks))
        self.assertNotEqual(a.grid.nest.sites, generate(grid, 15, .62, 6).grid.nest.sites)
        self.assertEqual(a, generate(grid, 15, .62, 5))
        for kind, (cols, rows) in product(("square", "triangle"), ((6, 3), (2, 5))):
            small = generate(Grid(cols, rows, kind=kind, mode="nest"), 15, 0, 0)
            self.assertGreaterEqual(small.candidate_count, 2)
            self.assertEqual(len(small.grid_snaps), 2)
        for rows in (2, 8, 9):
            tiny = generate(Grid(2, rows, kind="triangle", mode="nest"), 100, 0, 0)
            self.assertEqual(len(tiny.grid_snaps), 2)
        for kind, size in (("square", 2), ("square", 3)):
            with self.assertRaisesRegex(ValueError, "two nonempty blocks"):
                generate(Grid(size, size, kind=kind, mode="nest"), 100, 0, 0)

    def test_density_samples_distinct_sites_across_the_whole_grid(self):
        for kind in ("square", "triangle"):
            grid = Grid(kind=kind)
            points = {grid.point(i, j) for i in range(grid.cols) for j in range(grid.rows)}
            corners = {grid.point(i, j) for i in (0, 12) for j in (0, 12)}
            for density, count in ((1.2, 2), (2.5, 4), (24, 41), (100, 169)):
                with self.subTest(kind=kind, density=density):
                    sites = set(_sample_sites(grid, count, Random(0)))
                    self.assertEqual(len(sites), count)
                    self.assertLessEqual(sites, points)
                    layout = generate(grid, density, 0, 0)
                    self.assertEqual(layout.candidate_count, count)
                    anchors = {point for _, point in layout.grid_snaps}
                    self.assertEqual(len(anchors), len(layout.pegs))
                    self.assertLessEqual(anchors, sites)
                    if count == 169:
                        self.assertEqual(sites, points)
                        self.assertGreater(len(anchors), 6)
                    if count in (2, 4):
                        self.assertTrue(anchors.isdisjoint(corners))

    def test_supporting_tangents_include_only_exposed_arcs(self):
        # The middle circle lies on a straight support. A larger disk with
        # an interior center projects past it and must contribute an arc.
        circles = [Circle(Vec(x, y), 1) for x, y in
                   ((0, 0), (10, 0), (10, 10), (0, 10), (5, 10), (5, 5))]
        circles.append(Circle(Vec(5, 1), 3))
        for turn in (CW, CCW):
            indices = _exposed_indices(circles, turn)
            self.assertCountEqual(indices, [0, 1, 2, 3, 6])
            path = build_ring([circles[i] for i in indices], [turn] * len(indices))
            for line in path[::2]:
                normal = line.tangent(line.start).perp() * -turn
                for circle in circles:
                    distance = (circle.center - line.start).dot(normal)
                    self.assertLessEqual(distance + circle.radius, 1e-9)

    def test_grids_and_snaps(self):
        for kind in ("square", "triangle"):
            grid = Grid(4, 5, 2, kind, 1.5, r_type="area-equivalence")
            self.assertAlmostEqual(grid.radius, 3 * (.3536 if kind == "square" else .2625))
            perfect = Grid(4, 5, 2, kind, 1.5, r_type="grid-perfect")
            self.assertAlmostEqual(perfect.radius, 3 / math.sqrt(2) / 2 if kind == "square"
                                   else 3 * math.sqrt(3) / 6)
            anchor = grid.point(1, 0)
            self.assertAlmostEqual(anchor.length(), 2)
            self.assertEqual(anchor.y, 0 if kind == "square" else 1)
            with self.assertRaises(ValueError):
                snap(anchor, 3, Vec(0, 0))
            for direction in CARDINALS:
                peg = snap(anchor, 3, direction)
                self.assertAlmostEqual((peg.center + direction * 3 - anchor).length(), 0)
        with self.assertRaises(ValueError):
            snap(Vec(1, 1), 2, Vec(.6, .8))
        self.assertEqual(Grid().r_ratio_type, "chromatic")
        self.assertEqual(Grid().snap_type, "center")
        self.assertEqual(Grid().center_line_mode, "radial-max")
        self.assertEqual(Grid().slot_snap_type, "diameter")
        with self.assertRaises(ValueError):
            Grid(slot_snap_type="invalid")
        self.assertEqual(Grid().r_type, "grid-perfect")
        self.assertEqual((Grid().cols, Grid().rows), (13, 13))
        for name in RATIO_TYPES:
            grid = Grid(r_ratio_type=name)
            self.assertEqual(len(set(grid.ratios)), 6)
            self.assertEqual(grid.radii, tuple(grid.radius * x for x in grid.ratios))
            glyph = generate(grid, 38.2, 1, 8)
            self.assertTrue(all(p.radius in grid.radii for p in glyph.pegs))

    def test_chromatic_octave_when_cycle_ratio_is_two(self):
        terms = tuple(islice(_ratio_series("chromatic", 2), 120))
        self.assertEqual(terms[0], 1)
        self.assertEqual(terms[12], 2)
        for i, value in enumerate(terms[:-12]):
            self.assertEqual(terms[i + 12], 2 * value)
            self.assertAlmostEqual(terms[i + 1] / value, 2 ** (1 / 12))

    def test_default_chromatic_cycle_is_fixed_across_grids(self):
        terms = tuple(islice(_ratio_series("chromatic"), 25))
        self.assertEqual(terms[0], 1)
        self.assertEqual(terms[12], 4)
        self.assertEqual(terms[24], 16)
        for grid in (Grid(), Grid(17, 17, kind="triangle"), Grid(8, 23)):
            self.assertEqual(grid.r_cycle_ratio, 4)
            self.assertEqual(grid.r_mapping, "direct")
            self.assertAlmostEqual(grid.radii[-1] / grid.radii[0], 4 ** (10 / 12))

    def test_chromatic_cycle_ratio_controls_spacing_and_bridges(self):
        terms = tuple(islice(_ratio_series("chromatic", 4), 80))
        self.assertEqual(terms[12], 4)
        for i in range(68):
            self.assertEqual(terms[i + 6], 2 * terms[i])
            self.assertEqual(terms[i + 12], 4 * terms[i])
        for factor in (1.5, 2.75, 4):
            for kind in ("square", "triangle"):
                grid = Grid(17, 17, kind=kind, r_type="area-equivalence",
                            r_ratio_array=(1, 2, 4, 7, 9, 11), r_cycle_ratio=factor, r_mapping="direct")
                series = tuple(islice(_ratio_series("chromatic", factor), 120))
                target = .24 * 16 * grid.pitch
                peak = min(range(11, len(series)), key=lambda i: abs(grid.radius * series[i] - target))
                self.assertEqual(grid.r_ratio_array, (1, 2, 4, 7, 9, 11))
                for pitch, radius in zip(grid.r_ratio_array, grid.radii):
                    frequency = factor ** ((pitch - 1) / 12)
                    self.assertAlmostEqual(radius / grid.radii[0], frequency)
                    self.assertEqual(radius, grid.radius * series[peak - 11 + pitch])
                self.assertEqual(grid.bridge_radii[:-6], tuple(grid.radius * v for v in series[:peak - 10]))

    def test_near_uniform_cycle_selects_the_radius_target(self):
        grid = Grid(r_cycle_ratio=1.00000001)
        self.assertAlmostEqual(grid.radii[-1], .24 * 12 * grid.step, places=6)
        self.assertEqual(len(set(grid.radii)), 6)

    def test_chromatic_mappings_preserve_pitch_order_and_radius_range(self):
        arrays = (Grid.r_ratio_array, (1, 2, 4, 7, 9, 11), (0, 2, 4, 6, 8, 10))
        for indices, factor, kind in product(arrays, (2, 3.24, 4, 6, 6.5), ("square", "triangle")):
            make = partial(Grid, 17, 17, kind=kind, r_type="area-equivalence",
                           r_ratio_array=indices, r_cycle_ratio=factor)
            direct, inverse = make(r_mapping="direct"), make(r_mapping="inverse")
            self.assertEqual(direct.r_ratio_array, inverse.r_ratio_array)
            self.assertEqual(inverse.r_ratio_array, indices)
            self.assertEqual(direct.radii[::5], inverse.radii[::5])
            self.assertEqual(direct.bridge_radii[:-6], inverse.bridge_radii[:-6])
            for pitch, frequency, length in zip(indices, direct.radii, reversed(inverse.radii)):
                ratio = factor ** ((pitch - indices[0]) / 12)
                self.assertAlmostEqual(frequency / direct.radii[0], ratio)
                self.assertAlmostEqual(length / inverse.radii[-1], 1 / ratio)
            for grid in (direct, inverse):
                self.assertEqual(grid.bridge_radii[-6:], grid.radii)
        with self.assertRaises(ValueError):
            Grid(r_mapping="invalid")
        with self.assertRaises(ValueError):
            Grid(r_ratio_array=(0, 1, 2, 3, 4, 12))

    def test_inverse_mapping_reflects_selected_radii_after_grid_shift(self):
        indices = (1, 2, 4, 5, 7, 11)
        for series, size in product(RATIO_TYPES, (5, 80)):
            with self.subTest(series=series, size=size):
                make = partial(Grid, size, size, r_ratio_type=series, r_ratio_array=indices)
                direct, inverse = make(), make(r_mapping="inverse")
                self.assertEqual(inverse.r_ratio_array, indices)
                self.assertEqual(direct.radii[::5], inverse.radii[::5])
                self.assertEqual(direct.bridge_radii[:-6], inverse.bridge_radii[:-6])
                self.assertEqual(inverse.bridge_radii[-6:], inverse.radii)
                self.assertTrue(all(a < b for a, b in zip(inverse.radii, inverse.radii[1:])))
                for radius, reflected in zip(direct.radii, reversed(inverse.radii)):
                    self.assertAlmostEqual(radius * reflected / direct.radii[0] / direct.radii[-1], 1)

    def test_existing_series_preserve_arithmetic_mean_ratios(self):
        primes = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
        self.assertEqual(tuple(islice(_ratio_series("prime"), 12)), primes)
        self.assertEqual(tuple(islice(_ratio_series("natural"), 12)), tuple(range(1, 13)))
        for kind, base in (("golden", 1.272), ("supergolden", 1.2106)):
            self.assertEqual(tuple(islice(_ratio_series(kind), 12)),
                             tuple(base ** (n / 2) for n in range(12)))
            self.assertEqual(tuple(islice(_ratio_series("primary-" + kind), 12)),
                             tuple(base ** ((p - 2) / 12) for p in primes))
            grid = Grid(r_ratio_type=kind)
            self.assertAlmostEqual(grid.bridge_radii[1] / grid.radius, base ** .5)

    def test_oversized_initial_selection_keeps_grid_radius(self):
        indices = (1, 2, 3, 5, 7, 10)
        for kind, series in product(("square", "triangle"), RATIO_TYPES):
            with self.subTest(kind=kind, series=series):
                grid = Grid(kind=kind, r_ratio_type=series, r_ratio_array=indices, max_r_percent=1)
                terms = tuple(islice(_ratio_series(series), indices[-1] + 1))
                self.assertEqual(grid.ratios, tuple(terms[i] for i in indices))
                if series == "chromatic":
                    inverse = Grid(kind=kind, r_mapping="inverse", r_ratio_array=indices, max_r_percent=1)
                    for pitch, ratio in zip(indices, reversed(inverse.ratios)):
                        self.assertAlmostEqual(ratio, terms[-1] / 4 ** ((pitch - indices[0]) / 12))
                self.assertGreater(grid.radii[-1], .01 * (grid.cols - 1) * grid.pitch)
                self.assertEqual(grid.radii, tuple(grid.radius * ratio for ratio in grid.ratios))
                self.assertEqual(grid.bridge_radii, (grid.radius * terms[0],) + grid.radii)
                scaled = Grid(kind=kind, r_ratio_type=series, r_ratio_array=indices,
                              max_r_percent=1, multiplier=.5)
                self.assertEqual(scaled.bridge_radii, tuple(r / 2 for r in grid.bridge_radii))

    def test_ratio_array_preserves_spacing_and_targets_short_side(self):
        indices = (0, 1, 3, 5, 7, 10)
        self.assertEqual(Grid().r_ratio_array, indices)
        self.assertEqual(golden_grid().ratios, tuple(1.272 ** ((7 + i) / 2) for i in indices))
        self.assertEqual(Grid(2, 2, r_ratio_type="prime").ratios, (2, 3, 7, 13, 19, 31))
        self.assertEqual(consecutive_grid().ratios, tuple(1.272 ** ((12 + i) / 2) for i in CONSECUTIVE))
        for name, kind, offsets in product(RATIO_TYPES, ("square", "triangle"),
                                            (indices, CONSECUTIVE, (0, 2, 4, 6, 9, 11))):
            series = tuple(islice(_ratio_series(name), 150))
            grid_for = partial(Grid, kind=kind, r_ratio_type=name, r_ratio_array=offsets,
                               r_mapping="direct")
            small = grid_for(13, 13)
            self.assertEqual(small.ratios, grid_for(13, 80).ratios)
            for grid in (small, grid_for(80, 80)):
                target = .24 * min((grid.cols - 1) * grid.pitch, (grid.rows - 1) * grid.step)
                start = min(range(len(series) - offsets[-1]),
                            key=lambda i: abs(grid.radius * series[i + offsets[-1]] - target))
                self.assertEqual(grid.ratios, tuple(series[start + i] for i in offsets))
            scaled = grid_for(13, 13, step=36, multiplier=2)
            self.assertEqual(scaled.ratios, small.ratios)
            self.assertEqual(scaled.radii, tuple(4 * r for r in small.radii))

    def test_initial_circles_use_all_levels_except_the_smallest(self):
        grids = [Grid(kind=kind, r_ratio_type=name, multiplier=.25)
                 for kind, name in product(("square", "triangle"), RATIO_TYPES)]
        # Include levels far below and above the former span cutoffs, and the two-peg fallback.
        grids.extend((Grid(multiplier=.1), Grid(multiplier=2), Grid(2, 2)))
        for grid in grids:
            with self.subTest(grid=grid):
                # Dense outlines favor large radii. Include sparse samples too.
                sparse = min(100, 600 / (grid.cols * grid.rows))
                used = {peg.radius for seed in range(20) for density in (100, sparse)
                        for peg, _ in generate(grid, density, 0, seed).grid_snaps}
                self.assertEqual(used, set(grid.radii[1:]))

    def test_foundation_keeps_five_largest_levels_after_correction(self):
        grid = two_step_grid(snap_type="center")
        glyph = generate(grid, 24, .62, 58)
        self.assertTrue(glyph.supplements)
        self.assertTrue(all(glyph.pegs[i].radius in grid.radii[1:] for i in glyph.foundation))
        self.assertIn(grid.radii[0], [p.radius for p in glyph.pegs])
        self.assertIn(grid.radii[1], [glyph.pegs[i].radius for i, _, _ in glyph.resized_pegs])

    def test_max_r_percent_selects_a_usable_level(self):
        grid = Grid()
        self.assertEqual(grid.max_r_percent, 24)
        base = generate(grid, 24, 0, 0)
        self.assertIn(grid.radii[-1], [p.radius for p in base.pegs])
        for percent in (0, -1, 101, math.nan, math.inf):
            with self.assertRaises(ValueError):
                Grid(max_r_percent=percent)

    def test_radius_membership_for_all_stages(self):
        for mode, kind in product(SLOT_SNAP_TYPES, ("open", "closed")):
            seed = 23 if kind == "open" else 3
            grid = two_step_grid(slot_snap_type=mode, slot_type=kind, max_r_percent=25)
            glyph = generate(grid, 24, .62, seed, slot_prob=1, bump_prob=1)
            self.assertIsNotNone(glyph.extension)
            self.assertTrue(glyph.open_slot or glyph.cutout)
            allowed = set(grid.radii)
            for i, peg in enumerate(glyph.pegs):
                if glyph.open_slot and i == glyph.open_slot.inner_bend:
                    if mode == "diameter":
                        self.assertIn(peg.radius, grid.bridge_radii)
                        self.assertLess(peg.radius, min(allowed))
                else:
                    self.assertIn(peg.radius, allowed)
            if glyph.cutout:
                self.assertTrue(all(p.radius in allowed for p in glyph.cutout.pegs))
            self.assertTrue(all(p.radius in grid.radii[1:] for p, _ in glyph.grid_snaps))
            meta = ET.fromstring(render_svg(glyph, seed)).find("{*}metadata")
            self.assertEqual(tuple(map(float, meta.get("radiusRatios").split())), grid.ratios)

    def test_edge_mixes_axes_including_two_circle_fallback(self):
        for kind, direction, seed in product(("square", "triangle"), ("cw", "ccw"), (0, 15, 63)):
            grid = Grid(kind=kind, snap_type="edge")
            anchors = [grid.point(i, j) for i in range(grid.cols) for j in range(grid.rows)]
            for density in (24, 1.2):
                with self.subTest(kind=kind, direction=direction, seed=seed, density=density):
                    layout = generate(grid, density, 0, seed, direction)
                    self.assertEqual(layout, generate(grid, density, 0, seed, direction))
                    snapped = set()
                    # A radius of 18 or 36 can put several extrema on the grid.
                    # Check the specific anchor selected for each circle.
                    self.assertEqual([p for p, _ in layout.grid_snaps], layout.pegs)
                    for peg, anchor in layout.grid_snaps:
                        self.assertIn(anchor, anchors)
                        matches = [v for v in CARDINALS
                                   if (peg.center + v * peg.radius - anchor).length() < 1e-9]
                        self.assertEqual(len(matches), 1)
                        snapped.add(matches[0])
                    if density == 24:
                        self.assertEqual(snapped, set(CARDINALS))
                    else:
                        self.assertEqual(len(layout.pegs), 2)
                        self.assertEqual({abs(v.x) for v in snapped}, {0, 1})

    def test_directional_edge_placement(self):
        for kind in ("square", "triangle"):
            horizontal = Grid(kind=kind, snap_type="horizontal-edge")
            vertical = Grid(kind=kind, snap_type="vertical-edge")
            for i, side in ((0, -1), (11, 1)):
                anchor = horizontal.point(i, i)
                for edge in CARDINALS:
                    h = horizontal.place(anchor, 3, edge)
                    v = vertical.place(anchor, 3, edge)
                    self.assertEqual(h.center, anchor - Vec(edge.x or side, 0) * 3)
                    self.assertEqual(v.center, anchor - Vec(0, edge.y or side) * 3)

    def test_grid_crossings_exclude_ends_and_merge_shared_vertices(self):
        grid = Grid(5, 5, 1)
        self.assertEqual(grid.crossings(Vec(0, 0), Vec(4, 4)), [.25, .5, .75])
        self.assertEqual(grid.crossings(Vec(0, 1), Vec(4, 1)), [.25, .5, .75])
        self.assertEqual(grid.crossings(Vec(0, 0), Vec(1, 0)), [])
        self.assertEqual(grid.crossings(Vec(-1, -1), Vec(5, -1)), [])
        self.assertEqual(grid.crossings(Vec(0, 0), Vec(2, 1)), [.5])
        iso = Grid(5, 5, 1, "triangle")
        # The two diagonal directions cross a horizontal segment halfway
        # between adjacent columns, in addition to the vertical grid lines.
        hits = iso.crossings(Vec(0, 1.25), Vec(4 * iso.pitch, 1.25))
        self.assertEqual([round(t, 10) for t in hits], [i/8 for i in range(1, 8)])

    def test_isometric_lines_cover_exactly_the_neighbor_segments(self):
        for cols, rows in ((2, 2), (7, 3), (4, 9), (15, 22)):
            grid = Grid(cols, rows, 1, "triangle")
            points = [grid.point(i, j) for i in range(cols) for j in range(rows)]
            expected = {(a, b) for a, b in combinations(points, 2)
                        if math.isclose((b-a).length(), 1)}
            actual = set()
            for line in grid.lines():
                delta = line.end - line.start
                on_line = [p for p in points if abs((p-line.start).cross(delta)) < 1e-9
                           and (p-line.start).dot(p-line.end) <= 1e-9]
                self.assertEqual((on_line[0], on_line[-1]), (line.start, line.end))
                actual.update(zip(on_line, on_line[1:]))
            self.assertEqual(actual, expected)

    def test_independent_pair_trials(self):
        pairs = set(combinations(range(6), 2))
        self.assertEqual(set(_draw_pairs(6, 1, Random(0))), pairs)
        self.assertEqual(_draw_pairs(6, 0, Random(0)), [])
        expected = Random(73)
        selected = {pair for pair in sorted(pairs) if expected.random() < .4}
        self.assertEqual(set(_draw_pairs(6, .4, Random(73))), selected)

    def test_snap_skips_edges_leading_to_the_smallest_radius(self):
        grid = Grid()
        pegs = [Circle(grid.point(i, j), grid.radii[0])
                for i, j in ((0, 0), (12, 0), (12, 12), (0, 12))]
        layout = Layout(grid, pegs, build_ring(pegs, [CW] * 4))
        self.assertIs(_try_snap(layout, 0, 1, Random(0)), layout)

    def test_snapped_radius_is_smaller_than_the_first_circle_at_the_seam(self):
        glyph = generate(axial_grid(), 24, .62, 0)
        self.assertIn(len(glyph.pegs) - 1, [ref.target for ref in glyph.line_snaps])
        self.assertLess(glyph.pegs[-1].radius, glyph.pegs[0].radius)

    def test_two_stages_and_visible_tangency(self):
        multiple = diagonal = False
        grids = [Grid(kind=kind, snap_type=mode)
                 for kind, mode in product(("square", "triangle"), SNAP_TYPES)]
        grids.extend(Grid(2, 2, multiplier=3, snap_type=mode) for mode in SNAP_TYPES)
        for grid in grids:
            anchors = [grid.point(i, j) for i in range(grid.cols) for j in range(grid.rows)]
            extrema = {
                "horizontal-edge": (Vec(-1, 0), Vec(1, 0)),
                "vertical-edge": (Vec(0, -1), Vec(0, 1)),
            }.get(grid.snap_type, CARDINALS)
            for seed, outer in product(range(6), (CW, CCW)):
                direction = "cw" if outer == CW else "ccw"
                base = generate(grid, 100, 0, seed, direction)
                self.assertFalse(base.line_snaps)
                self.assertEqual(base.turns, [outer] * len(base.pegs))
                for prob in (.4, 1):
                    layout = generate(grid, 100, prob, seed, direction)
                    pegs = layout.pegs
                    self.assertEqual(len(layout.foundation), len(base.pegs))
                    for i, original in zip(layout.foundation, base.pegs):
                        self.assertEqual(layout.turns[i], outer)
                        peg = pegs[i]
                        self.assertIn(peg.radius, grid.radii[1:])
                        self.assertEqual(peg.center, original.center)
                        if peg.radius != original.radius:
                            self.assertIn(i+1, layout.supplements)
                            self.assertLess(peg.radius, original.radius)
                            self.assertIn(peg.radius, grid.radii)
                        if grid.snap_type == "center":
                            self.assertIn(peg.center, anchors)
                        else:
                            points = [original.center + d * original.radius for d in extrema]
                            self.assertTrue(any((p - q).length() < 1e-9 for p in points for q in anchors))
                    self.assertEqual(len(layout.supplements), len(layout.supplement_targets))
                    order = sorted([*layout.foundation, *(ref.target for ref in layout.line_snaps)])
                    for k, j in zip(layout.supplements, layout.supplement_targets):
                        self.assertEqual(j, order[(order.index(k-1) + 2) % len(order)])
                        a, e, b = pegs[k-1], pegs[k], pegs[j]
                        self.assertEqual(a.radius, e.radius)
                        self.assertAlmostEqual((e.center-a.center).length(), .38 * (b.center-a.center).length())
                        self.assertAlmostEqual(layout.arc(k - 1).span, math.pi, places=9)
                    multiple |= len(layout.line_snaps) > 1
                    pairs = set()
                    for ref in layout.line_snaps:
                        self.assertTrue({ref.start, ref.end}.issubset(layout.foundation))
                        self.assertNotIn(ref.target, layout.foundation)
                        self.assertEqual(layout.turns[ref.target], -outer)
                        self.assertEqual(layout.turns[ref.target - 1], outer)
                        self.assertEqual(layout.turns[(ref.target + 1) % len(pegs)], outer)
                        self.assertNotIn((ref.start, ref.end), pairs)
                        pairs.add((ref.start, ref.end))
                        start = pegs[ref.start].center
                        delta = pegs[ref.end].center - start
                        target = pegs[ref.target]
                        self.assertLess(target.radius, pegs[(ref.target + 1) % len(pegs)].radius)
                        t = (target.center - start).dot(delta) / delta.dot(delta)
                        self.assertTrue(0 < t < 1)
                        foot = start + delta * t
                        radial = target.center - foot
                        self.assertLess((foot - ref.point).length(), 1e-9)
                        if ref.axial:
                            links = (layout.edge(ref.target - 1), layout.edge(ref.target))
                            self.assertTrue(any(min(abs(e.start.x - e.end.x), abs(e.start.y - e.end.y))
                                                < 1e-8 for e in links))
                        self.assertAlmostEqual(radial.length(), target.radius)
                        diagonal |= min(abs(radial.x), abs(radial.y)) > 1e-5
                        arcs = [a for a in decode_path(path_data(layout.path))
                                if isinstance(a, Arc) and (a.circle.center - target.center).length() < 1e-6]
                        self.assertTrue(any(a.contains_angle(foot, 1e-6) and
                                            abs(a.tangent(foot).cross(delta.unit())) < 1e-7
                                            for a in arcs))
        self.assertTrue(multiple and diagonal)

    def test_half_turn_supplement_and_closing_edge(self):
        # The original sweep exceeds a half-turn in both traversal directions.
        a = Circle(Vec(0, 0), 2)
        b = Circle(Vec(10, -.5), 1)
        prev = Circle(Vec(10.1, .5), 1)
        for pegs, turn, following in (([a, b, prev], CW, b), ([b, prev, a], CW, b),
                                      ([a, prev, b], CCW, prev), ([prev, b, a], CCW, prev)):
            path = build_ring(pegs, [turn]*3)
            self.assertGreater(path[2*pegs.index(a)-1].span, math.pi)
            layout = _supplement(Layout(Grid(), pegs, path))
            self.assertEqual(len(layout.supplements), 1)
            k = layout.supplements[0]
            e = layout.pegs[k]
            self.assertEqual(e.radius, a.radius)
            incoming = layout.edge(k - 2)
            axis = incoming.tangent(incoming.end) * -1
            target = pegs[(pegs.index(a) + 2) % len(pegs)]
            self.assertEqual(layout.pegs[layout.supplement_targets[0]], target)
            expected = a.center + axis * (.38 * (target.center - a.center).length())
            self.assertLess((e.center - expected).length(), 1e-10)
            self.assertAlmostEqual(layout.arc(k - 1).span, math.pi)
            self.assertNotAlmostEqual((e.center-a.center).length(), .38 * (following.center-a.center).length())
            self.assertEqual(layout.pegs[k-1], a)
            self.assertEqual(layout.pegs[(k+1) % len(layout.pegs)], following)
            self.assertEqual([layout.pegs[i] for i in layout.foundation], pegs)
        # At an existing exact half-turn a parallel insertion can collapse E.
        exact = [a, Circle(Vec(10, -1), 1), Circle(Vec(10, 1), 1)]
        original = Layout(Grid(), exact, build_ring(exact, [CW] * 3))
        self.assertIs(_supplement(original), original)
        # Equal collinear radii would introduce a vanishing arc.
        pair = [a, Circle(Vec(10, 0), 2)]
        original = Layout(Grid(), pair, build_ring(pair, [CW, CW]))
        self.assertIs(_supplement(original), original)

    def test_original_circles_and_anchors_only_for_resized_pegs(self):
        seeds = {"vertical-edge": 3, "horizontal-edge": 3, "edge": 12, "center": 11}
        cases = [(golden_grid(max_r_percent=25, snap_type=mode), seeds[mode]) for mode in SNAP_TYPES]
        cases.append((golden_grid(max_r_percent=25, kind="triangle"), 21))
        for grid, seed in cases:
            with self.subTest(grid=grid, seed=seed):
                base = generate(grid, 24, 0, seed)
                glyph = generate(grid, 24, .62, seed)
                plain = ET.fromstring(render_svg(glyph, seed))
                root = ET.fromstring(render_svg(glyph, seed, margin=0, guides=True))
                self.assertIsNone(plain.find(".//*[@id='original-pegs']"))
                self.assertEqual(plain.find(".//{*}path").get("d"), root.find(".//{*}path").get("d"))
                x, y, w, h = map(float, root.get("viewBox").split())
                resized = [(i, p) for i, p in zip(glyph.foundation, base.pegs)
                           if p.radius > glyph.pegs[i].radius]
                self.assertTrue(resized)
                self.assertEqual(len(root.findall(".//*[@id='original-pegs']/*")), 2 * len(resized))
                anchors = [grid.point(i, j) for i in range(grid.cols) for j in range(grid.rows)]
                for i, p in resized:
                    node = root.find(f".//*[@id='original-peg-{i}']")
                    self.assertEqual(Vec(float(node.get("cx")), float(node.get("cy"))), p.center)
                    self.assertEqual(float(node.get("r")), p.radius)
                    self.assertTrue(node.get("stroke-dasharray"))
                    self.assertGreaterEqual(p.center.x - p.radius, x)
                    self.assertGreaterEqual(p.center.y - p.radius, y)
                    self.assertLessEqual(p.center.x + p.radius, x + w)
                    self.assertLessEqual(p.center.y + p.radius, y + h)
                    dot = root.find(f".//*[@id='original-snap-{i}']")
                    point = Vec(float(dot.get("cx")), float(dot.get("cy")))
                    self.assertIn(point, anchors)
                    self.assertAlmostEqual((point - p.center).length(),
                                           0 if grid.snap_type == "center" else p.radius)
                unchanged = ET.fromstring(render_svg(base, seed, guides=True))
                self.assertIsNone(unchanged.find(".//*[@id='original-pegs']"))

    def test_guides_only_show_snapped_pairs_and_the_slot_axis(self):
        for mode, seed, prob, chance in (("closed", 0, 0, 0), ("closed", 1, .62, 0),
                                         ("closed", 1, .62, 1), ("open", 3, .62, 1)):
            grid = two_step_grid(slot_type=mode, snap_type="center") if mode == "open" else golden_grid()
            layout = generate(grid, 24, prob, seed, slot_prob=chance, bump_prob=1)
            root = ET.fromstring(render_svg(layout, seed, guides=True))
            pegs = layout.pegs
            self.assertEqual(len(root.findall(".//*[@id='pegs']/*")),
                             len(pegs) + (2 if layout.cutout else 0))
            expected = [Line(pegs[r.start].center, pegs[r.end].center) for r in layout.line_snaps]
            if chance:
                if mode == "closed":
                    a, b = layout.cutout.pegs
                    expected.append(Line(a.center, b.center))
                else:
                    slot = layout.open_slot
                    cap = pegs[slot.cap]
                    u = (cap.center - slot.tip).unit()
                    length = (slot.reference.end - slot.reference.start).length()
                    self.assertEqual(slot.axis.start, cap.center)
                    delta = slot.axis.end - slot.axis.start
                    self.assertAlmostEqual(delta.cross(u), 0)
                    self.assertIn(round(delta.dot(u) / length, 8), (.24, .38))
                    expected.append(slot.axis)
            lines = root.findall(".//*[@id='centers']/*")
            actual = [Line(*(Vec(float(e.get("x"+k)), float(e.get("y"+k)))
                             for k in ("1", "2"))) for e in lines]
            self.assertCountEqual(actual, expected)
            self.assertEqual(len(root.findall(".//*[@id='slot-axis']")), chance)
            for marker in ("snap-line", "snap-point"):
                self.assertEqual(root.find(f".//*[@id='{marker}']") is not None, bool(layout.line_snaps))
            self.assertEqual(len(root.findall(".//{*}snap")), len(layout.line_snaps))

    def test_bounds_and_layers(self):
        for kind in ("square", "triangle"):
            grid = Grid(kind=kind, multiplier=3)
            layout = generate(grid, 2.5, .4, 23)
            self.assertLessEqual(len(layout.pegs), 8)
            for guides in (True, False):
                root = ET.fromstring(render_svg(layout, 23, 7, stroke=True, stroke_width=20, guides=guides))
                self.assertEqual(root.find(".//*[@id='guides']") is not None, guides)
                self.assertEqual(len(root.findall(".//*[@id='contacts']/*")),
                                 (len(layout.path) + (4 if layout.cutout else 0)) if guides else 0)
                x, y, w, h = map(float, root.get("viewBox").split())
                self.assertEqual([w, h], [float(root.get(k)) for k in ("width", "height")])
                for c in layout.pegs:
                    self.assertGreaterEqual(min(c.center.x - x, x + w - c.center.x,
                                                c.center.y - y, y + h - c.center.y), c.radius + 17 - 1e-9)
                for edge in grid.lines():
                    for p in (edge.start, edge.end):
                        self.assertTrue(x + 7 <= p.x <= x + w - 7)
                        self.assertTrue(y + 7 <= p.y <= y + h - 7)


if __name__ == "__main__":
    unittest.main()
