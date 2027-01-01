from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
from xml.etree import ElementTree as ET

from gen_xylemical_svg.cli import main, parser


ROOT = Path(__file__).resolve().parents[1]


class CommandTests(unittest.TestCase):
    def run_cli(self, *args):
        return subprocess.run([sys.executable, *args], cwd=ROOT, text=True,
                              capture_output=True, check=True).stdout

    def test_help(self):
        for command in (("gen-xylemical-svg",), ("xylemical-svg",),
                        ("-m", "gen_xylemical_svg")):
            self.assertIn("--cross-prob", self.run_cli(*command))

    def test_placement_defaults(self):
        opts = parser().parse_args([])
        self.assertEqual(opts.grid_size, (13, 13))
        self.assertEqual(opts.grid_mode, "regular")
        self.assertEqual(opts.r_type, "grid-perfect")
        self.assertEqual(opts.r_scale, 1.0)
        self.assertEqual(opts.rotation_direction, "ccw")
        self.assertEqual(opts.density, 15)
        self.assertFalse(opts.no_background)
        self.assertEqual(opts.cross_prob, 62)
        self.assertEqual(opts.center_line_mode, "radial-max")
        self.assertEqual(opts.supplement_snap_type, "tangent")
        self.assertFalse(opts.axial_tangents)
        self.assertEqual(opts.max_r_percent, 24)
        self.assertEqual(opts.r_ratio_array, (0, 1, 3, 5, 7, 10))
        self.assertEqual(opts.r_ratio_type, "chromatic")
        self.assertFalse(hasattr(opts, "chromatic_cycle_ratio"))
        self.assertEqual(opts.r_mapping, "direct")
        self.assertFalse(hasattr(opts, "r_power"))
        self.assertEqual(opts.slot_prob, 38)
        self.assertEqual(opts.bump_prob, 100)
        self.assertEqual(opts.snap_type, "center")
        self.assertEqual(opts.slot_snap_type, "diameter")
        self.assertEqual(opts.slot_type, "closed")

    def test_radial_center_lines_and_guides(self):
        with tempfile.TemporaryDirectory() as temp:
            def sample(name, *options):
                dest = Path(temp) / name
                self.run_cli("gen-xylemical-svg", "--seed", "9", "--guides", *options, "-o", dest)
                return dest.read_bytes()

            default = sample("default.svg")
            self.assertEqual(default, sample("explicit.svg", "--center-line-mode", "radial-max",
                                             "--chromatic-cycle-ratio", "4", "--bump-prob", "100",
                                             "--density", "15"))
            self.assertNotIn(b"radial-origin", sample("all.svg", "--center-line-mode", "all"))
            for mode in ("radial", "radial-max"):
                radial = ET.fromstring(sample(f"{mode}.svg", "--center-line-mode", mode))
                meta = radial.find("{*}metadata")
                self.assertEqual(meta.get("centerLineMode"), mode)
                snaps = meta.findall("{*}snap")
                self.assertGreaterEqual(len(snaps), 2)
                self.assertEqual({s.get("start") for s in snaps}, {meta.get("radialOrigin")})
                dot = radial.find(".//*[@id='radial-origin']")
                lines = [line for line in radial.find(".//*[@id='centers']")
                         if line.get("id").startswith("snap-line")]
                self.assertEqual(len(lines), len(snaps))
                self.assertEqual({(line.get("x1"), line.get("y1")) for line in lines},
                                 {(dot.get("cx"), dot.get("cy"))})
                off = ET.fromstring(sample(f"{mode}-off.svg", "--center-line-mode", mode,
                                           "--cross-prob", "0"))
                self.assertIsNone(off.find(".//*[@id='radial-origin']"))
                self.assertNotIn("radialOrigin", off.find("{*}metadata").attrib)
                self.assertIsNone(off.find(".//{*}snap"))

    def test_supplement_snap_type(self):
        with tempfile.TemporaryDirectory() as temp:
            def sample(name, *options):
                dest = Path(temp) / name
                self.run_cli("gen-xylemical-svg", "--seed", "3", "--guides", *options, "-o", dest)
                return dest.read_bytes()

            default = sample("default.svg")
            self.assertEqual(default, sample("tangent.svg", "--supplement-snap-type", "tangent"))
            other = ET.fromstring(sample("ac.svg", "--supplement-snap-type", "center-line"))
            meta = other.find("{*}metadata")
            self.assertEqual(meta.get("supplementSnapType"), "center-line")
            indices = list(map(int, meta.get("supplements").split()))
            targets = list(map(int, meta.get("supplementTargets").split()))
            self.assertEqual(targets, [i + 1 for i in indices])
            self.assertNotEqual(other.find(".//{*}path").get("d"),
                                ET.fromstring(default).find(".//{*}path").get("d"))

    def test_axial_tangents_are_opt_in(self):
        with tempfile.TemporaryDirectory() as temp:
            def sample(name, *options):
                dest = Path(temp) / name
                self.run_cli("gen-xylemical-svg", "--grid-mode", "nest", "--r-ratio-type", "golden",
                             "--seed", "1462", "--guides", *options, "-o", dest)
                return dest.read_bytes()

            regular = ET.fromstring(sample("grid.svg"))
            self.assertEqual(regular.find("{*}metadata").get("axialTangents"), "false")
            self.assertIsNone(regular.find(".//{*}snap[@alignment]"))
            with redirect_stderr(StringIO()), self.assertRaises(SystemExit):
                parser().parse_args(["-A"])
            glyph = ET.fromstring(sample("axial.svg", "--axial-tangents"))
            self.assertEqual(glyph.find("{*}metadata").get("axialTangents"), "true")
            self.assertIsNotNone(glyph.find(".//{*}snap[@alignment]"))

    def test_horizontal_pair_option(self):
        self.assertIsNone(parser().parse_args([]).horizontal_pair)
        self.assertEqual(parser().parse_args([]).pair_min_percent, 38)
        self.assertEqual(parser().parse_args(["--horizontal-pair"]).horizontal_pair, "either")
        with tempfile.TemporaryDirectory() as temp:
            for selection in ("top", "bottom", "both", "either"):
                out = Path(temp) / (selection + ".svg")
                self.run_cli("gen-xylemical-svg", "--horizontal-pair", selection, "--seed", "1",
                             "--cross-prob", "0", "-o", out)
                metadata = ET.parse(out).find("{*}metadata")
                self.assertEqual(metadata.get("horizontalPair"), selection)
                self.assertEqual(metadata.get("pairMinPercent"), "38")
            out = Path(temp) / "custom.svg"
            self.run_cli("gen-xylemical-svg", "--horizontal-pair", "--pair-min-percent", "62.5",
                         "--seed", "0", "-o", out)
            self.assertEqual(ET.parse(out).find("{*}metadata").get("pairMinPercent"), "62.5")

    def test_nest_guide_symbols_and_batch_seeds(self):
        with tempfile.TemporaryDirectory() as temp:
            for kind, arms in (("square", 2), ("triangle", 3)):
                args = ["--grid-mode", "nest", "--grid-type", kind]
                out = Path(temp) / kind
                self.run_cli("gen-xylemical-svg", *args, "--seed", "0", "--count", "2", "--guides", "-o", out)
                markers = []
                for seed in (0, 1):
                    svg = ET.parse(out / f"xylemical-{seed}.svg")
                    meta = svg.find("{*}metadata")
                    self.assertEqual(meta.get("gridMode"), "nest")
                    self.assertEqual(len(svg.findall(".//*[@id='snap-site']/{*}line")), arms)
                    grid = svg.find(".//*[@id='grid']")
                    self.assertEqual(grid.findall("{*}line"), [])
                    sites = {(p.get("x"), p.get("y")) for p in grid.findall("{*}use")}
                    self.assertEqual(len(sites), int(meta.get("gridSites")))
                    self.assertLessEqual(int(meta.get("candidates")), int(meta.get("gridBlocks")))
                    self.assertGreater(len(sites), int(meta.get("candidates")))
                    markers.append(sites)
                self.assertNotEqual(*markers)
                self.run_cli("-m", "gen_xylemical_svg", *args, "--seed", "1", "-o", out / "plain.svg")
                plain = ET.parse(out / "plain.svg")
                self.assertIsNone(plain.find(".//*[@id='guides']"))
                self.assertEqual(plain.find(".//{*}path").get("d"), svg.find(".//{*}path").get("d"))

    def test_nest_full_density_samples_each_block_once(self):
        with tempfile.TemporaryDirectory() as temp:
            for kind, size, seed, count in (("square", "12x12", "0", 16), ("triangle", "12x12", "0", 12),
                                            ("triangle", "14x14", "0", 14),
                                            ("square", "13x13", "1", 21), ("square", "14x14", "1", 21),
                                            ("square", "14x14", "5", 19), ("square", "12x14", "1", 17)):
                out = Path(temp) / f"{kind}-{size}-{seed}.svg"
                self.run_cli("gen-xylemical-svg", "--grid-mode", "nest", "--grid-type", kind,
                             "--grid-size", size, "--density", "100", "--seed", seed, "-o", out)
                meta = ET.parse(out).find("{*}metadata")
                self.assertEqual(int(meta.get("gridBlocks")), count)
                self.assertEqual(int(meta.get("candidates")), count)
                self.assertGreater(int(meta.get("gridSites")), count)

    def test_guides_omit_unused_candidates(self):
        with tempfile.TemporaryDirectory() as temp:
            for kind in ("square", "triangle"):
                paths = []
                for density, count in ((24, 41), (100, 169)):
                    dest = Path(temp) / f"{kind}-{density}.svg"
                    self.run_cli("gen-xylemical-svg", "--grid-type", kind, "--density", str(density),
                                 "--seed", "0", "--cross-prob", "0", "--guides", "-o", dest)
                    svg = ET.parse(dest)
                    meta = svg.find("{*}metadata")
                    visible = svg.findall(".//*[@id='pegs']/{*}circle")
                    self.assertEqual(int(meta.get("candidates")), count)
                    self.assertLess(len(visible), count)
                    self.assertEqual(int(meta.get("foundation")), len(visible))
                    self.assertEqual(int(meta.get("active")), len(visible))
                    self.assertIsNone(svg.find(".//*[@id='original-pegs']"))
                    paths.append(svg.find(".//{*}path").get("d"))
                self.assertNotEqual(*paths)

    def test_radius_scale_preserves_selected_ratios(self):
        with tempfile.TemporaryDirectory() as temp:
            def sample(name, *args):
                dest = Path(temp) / name
                self.run_cli("gen-xylemical-svg", "--seed", "0", "--density", "1.2",
                             "--guides", "--cross-prob", "0", "-o", dest, *args)
                svg = ET.parse(dest)
                ratios = svg.find("{*}metadata").get("radiusRatios")
                radii = [float(c.get("r")) for c in svg.findall(".//*[@id='pegs']/{*}circle")]
                self.assertEqual(len(radii), 2)
                return ratios, radii

            ratios, radii = sample("default.svg")
            scaled_ratios, scaled_radii = sample("scaled.svg", "--r-scale", "1.5")
            self.assertEqual(scaled_ratios, ratios)
            for radius, scaled in zip(radii, scaled_radii):
                self.assertAlmostEqual(scaled, radius * 1.5)

    def test_max_r_percent(self):
        with tempfile.TemporaryDirectory() as temp:
            def sample(name, *args):
                dest = Path(temp) / name
                self.run_cli("gen-xylemical-svg", "--seed", "0", "-o", dest, *args)
                return dest.read_bytes()

            default = sample("default.svg")
            self.assertEqual(default, sample("explicit.svg", "--r-max-percent", "24"))
            self.assertEqual(default, sample("chromatic.svg", "--r-ratio-type", "chromatic"))
            self.assertEqual(default, sample("cycle.svg", "--chromatic-cycle-ratio", "4",
                                             "--r-mapping", "direct"))
            self.assertEqual(default, sample("alias.svg", "--max-r-percent", "24"))
            custom = sample("custom.svg", "--r-max-percent", "38.5")
            for data, percent, shift in ((default, "24", 8), (custom, "38.5", 12)):
                meta = ET.fromstring(data).find("{*}metadata")
                self.assertEqual(meta.get("maxRPercent"), percent)
                self.assertEqual(meta.get("cycleRatio"), "4")
                self.assertEqual(meta.get("radiusMapping"), "direct")
                ratios = tuple(map(float, meta.get("radiusRatios").split()))
                self.assertEqual(meta.get("ratioArray"), "0 1 3 5 7 10")
                self.assertNotIn("radiusIndices", meta.attrib)
                for pitch, ratio in zip((0, 1, 3, 5, 7, 10), ratios):
                    self.assertAlmostEqual(ratio, 4 ** ((shift + pitch) / 12))
                self.assertAlmostEqual(float(meta.get("radiusUnit")), 9 / 2 ** .5)

    def test_ratio_array_cli_and_metadata(self):
        with tempfile.TemporaryDirectory() as temp:
            dest = Path(temp) / "custom.svg"
            self.run_cli("-m", "gen_xylemical_svg", "--r-ratio-array", "1  2 3  4 5 7",
                         "--chromatic-cycle-ratio", "2", "--r-mapping", "inverse",
                         "--seed", "0", "-o", dest)
            meta = ET.parse(dest).find("{*}metadata")
            self.assertEqual(meta.get("ratioArray"), "1 2 3 4 5 7")
            self.assertEqual(meta.get("cycleRatio"), "2")
            self.assertEqual(meta.get("radiusMapping"), "inverse")
            self.assertNotIn("radiusIndices", meta.attrib)
            self.assertEqual(meta.get("ratioType"), "chromatic")
            self.assertNotIn("ratioPower", meta.attrib)
            self.assertNotIn("ratioPowerMode", meta.attrib)
            ratios = tuple(map(float, meta.get("radiusRatios").split()))
            self.assertEqual(len(ratios), 6)
            for pitch, ratio in zip((1, 2, 3, 4, 5, 7), reversed(ratios)):
                self.assertAlmostEqual(ratio, 8 / 2 ** ((pitch - 1) / 12))

    def test_cycle_ratio_for_chromatic_slots(self):
        with tempfile.TemporaryDirectory() as temp:
            for mode, seed in (("closed", "0"), ("open", "5")):
                dest = Path(temp) / f"{mode}.svg"
                self.run_cli("-m", "gen_xylemical_svg", "--chromatic-cycle-ratio", "4", "--seed", seed,
                             "--slot-type", mode, "--slot-prob", "100", "--guides", "-o", dest)
                svg = ET.parse(dest)
                meta = svg.find("{*}metadata")
                self.assertEqual(meta.get("cycleRatio"), "4")
                ratios = tuple(map(float, meta.get("radiusRatios").split()))
                self.assertAlmostEqual(ratios[-1] / ratios[0], 4 ** (10 / 12))
                self.assertIsNotNone(svg.find(".//*[@id='slot-axis']"))
                self.assertEqual(svg.find(".//*[@id='slot-mouth']") is not None, mode == "open")

    def test_invalid_cycle_ratio(self):
        with tempfile.TemporaryDirectory() as temp:
            for value in ("1", "0", "-4", "nan", "inf", "4%"):
                with self.subTest(value=value), redirect_stderr(StringIO()), self.assertRaises(SystemExit):
                    main(["--chromatic-cycle-ratio", value, "-o", temp])
            self.assertFalse(list(Path(temp).iterdir()))

    def test_cycle_ratio_requires_chromatic_even_for_default_value(self):
        with tempfile.TemporaryDirectory() as temp:
            for value in ("6", "4"):
                with self.subTest(value=value):
                    with redirect_stderr(StringIO()) as err, self.assertRaises(SystemExit) as exc:
                        main(["--chromatic-cycle-ratio", value, "--r-ratio-type", "golden", "-o", temp])
                    self.assertEqual(exc.exception.code, 2)
                    self.assertIn("--chromatic-cycle-ratio requires --r-ratio-type chromatic", err.getvalue())
            self.assertFalse(list(Path(temp).iterdir()))

    def test_reject_removed_radius_power(self):
        for value in ("auto", "1", "-1"):
            with self.subTest(value=value), redirect_stderr(StringIO()), self.assertRaises(SystemExit):
                parser().parse_args(["--r-power", value])

    def test_reject_invalid_ratio_array(self):
        for value in ("", "0 1 2 3 4 12", "0 1 2 3 4", "0 1 2 3 4 5 6", "0 1 1 4 7 9", "0 2 1 4 7 9",
                      "-1 0 1 2 3 4", "0 1 2.5 3 4 5", "0 1 2 3 4 5%"):
            with self.subTest(value=value), redirect_stderr(StringIO()), self.assertRaises(SystemExit):
                main(["--r-ratio-array", value])

    def test_non_chromatic_mapping_and_metadata(self):
        with tempfile.TemporaryDirectory() as temp:
            for name in ("golden", "supergolden", "primary-golden", "primary-supergolden", "natural", "prime"):
                for mapping in ("direct", "inverse"):
                    with self.subTest(series=name, mapping=mapping):
                        out = Path(temp) / f"{name}-{mapping}.svg"
                        self.run_cli("-m", "gen_xylemical_svg", "--r-ratio-type", name,
                                     "--r-mapping", mapping, "--seed", "5", "-o", out)
                        meta = ET.parse(out).find("{*}metadata")
                        self.assertEqual(meta.get("ratioType"), name)
                        self.assertNotIn("cycleRatio", meta.attrib)
                        self.assertEqual(meta.get("radiusMapping"), mapping)
                        self.assertNotIn("radiusIndices", meta.attrib)
                        self.assertEqual(len(meta.get("radiusRatios").split()), 6)

    def test_directional_edge_modes(self):
        with tempfile.TemporaryDirectory() as temp:
            for mode in ("horizontal-edge", "vertical-edge"):
                dest = Path(temp) / f"{mode}.svg"
                self.run_cli("gen-xylemical-svg", "--snap-type", mode, "--seed", "15",
                             "--guides", "-o", dest)
                svg = ET.parse(dest)
                self.assertEqual(svg.find("{*}metadata").get("snapType"), mode)
                self.assertIsNotNone(svg.find(".//*[@id='guides']"))

    def test_slot_and_bump_probabilities(self):
        with tempfile.TemporaryDirectory() as temp, redirect_stdout(StringIO()):
            def sample(name, *options):
                dest = Path(temp) / f"{name}.svg"
                self.assertEqual(main(["--r-ratio-type", "golden", "--seed", "3", "--density", "24", "--snap-type", "vertical-edge",
                                       "--r-max-percent", "25", "--center-line-mode", "all",
                                       "-o", str(dest), *options]), 0)
                return dest.read_bytes()

            self.assertEqual(sample("default"), sample("explicit", "--slot-prob", "38",
                                                       "--bump-prob", "100"))
            opts = parser().parse_args(["--slot-prob", "37.5", "--bump-prob", "60.5"])
            self.assertEqual((opts.slot_prob, opts.bump_prob), (37.5, 60.5))
            # Seed 3 has room for both features in all four combinations.
            for slot in (0, 100):
                for bump in (0, 100):
                    svg = sample(f"{slot}-{bump}", "--slot-prob", str(slot),
                                 "--bump-prob", str(bump))
                    meta = ET.fromstring(svg).find("{*}metadata")
                    self.assertEqual("cutoutStart" in meta.attrib, bool(slot))
                    self.assertEqual(meta.get("extension") == "bump", bool(bump))

    def test_clockwise_bump_and_guides(self):
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp) / "clockwise.svg"
            self.run_cli("gen-xylemical-svg", "--rotation-direction", "cw", "--r-ratio-type", "golden", "--seed", "1", "--density", "24",
                         "--center-line-mode", "all", "--guides", "-o", out)
            svg = ET.parse(out)
            meta = svg.find("{*}metadata")
            self.assertEqual(meta.get("rotationDirection"), "cw")
            self.assertEqual(meta.get("extension"), "bump")
            for marker in ("bump-approach", "bump-contact", "bump-shoulder", "bump-tip", "bump-snap"):
                self.assertIsNotNone(svg.find(f".//*[@id='{marker}']"))

    def test_open_and_closed_slots(self):
        with tempfile.TemporaryDirectory() as temp:
            def run(name, *options):
                dest = Path(temp) / f"{name}.svg"
                self.run_cli("gen-xylemical-svg", "--r-ratio-type", "golden", "--seed", "1", "--grid-size", "20x10", "--r-ratio-array", "0 2 4 6 8 10",
                             "--r-max-percent", "25", "--cross-prob", "36", "--slot-prob", "100", "--bump-prob", "0",
                             "--snap-type", "vertical-edge", "--density", "24",
                             "--guides", "-o", dest, *options)
                return dest.read_bytes()

            closed = run("default")
            self.assertEqual(closed, run("closed", "--slot-type", "closed"))
            self.assertEqual(ET.fromstring(closed).find(".//{*}path").get("d").count("M "), 2)
            for mode in ("open", "random"):
                data = run(mode, "--slot-type", mode, "--unfill", "--stroke")
                self.assertEqual(data, run(mode + "-repeat", "--slot-type", mode,
                                           "--unfill", "--stroke"))
                svg = ET.fromstring(data)
                meta = svg.find("{*}metadata")
                self.assertEqual(meta.get("slotMode"), mode)
                self.assertEqual(meta.get("slotType"), "open")
                self.assertIsNotNone(svg.find(".//*[@id='slot-mouth']"))
                path = svg.find(".//{*}path")
                self.assertEqual(path.get("d").count("M "), 1)
                self.assertEqual(path.get("d").count("Z"), 1)
                self.assertEqual(path.get("fill"), "none")

    def test_diameter_outline_and_guides(self):
        with tempfile.TemporaryDirectory() as temp:
            args = ["--r-ratio-type", "golden", "--seed", "3", "--density", "24", "--slot-prob", "100", "--bump-prob", "100", "--slot-type", "open",
                    "--center-line-mode", "all", "--r-ratio-array", "0 2 4 6 8 10", "--slot-snap-type", "diameter", "--guides", "--stroke", "--unfill"]
            out = Path(temp) / "diameter.svg"
            self.run_cli("gen-xylemical-svg", *args, "-o", out)
            other = Path(temp) / "repeat.svg"
            self.run_cli("-m", "gen_xylemical_svg", *args, "-o", other)
            self.assertEqual(out.read_bytes(), other.read_bytes())
            root = ET.parse(out)
            meta = root.find("{*}metadata")
            self.assertEqual(meta.get("slotSnapType"), "diameter")
            self.assertEqual(meta.get("cutoutSnap"), "tip")
            bridge = root.find(".//*[@id='slot-inner-bend']")
            self.assertEqual(meta.get("slotBridgeRadius"), bridge.get("r"))
            diameter = root.find(".//*[@id='slot-bridge-diameter']")
            dx = float(diameter.get("x2")) - float(diameter.get("x1"))
            dy = float(diameter.get("y2")) - float(diameter.get("y1"))
            self.assertAlmostEqual((dx*dx + dy*dy)**.5, 2 * float(bridge.get("r")))

    def test_slot_snap_modes(self):
        with tempfile.TemporaryDirectory() as temp:
            def run(name, *options):
                dest = Path(temp) / name
                self.run_cli("gen-xylemical-svg", "--r-ratio-type", "golden", "--seed", "37", "--r-max-percent", "25", "--slot-prob", "100",
                             "--bump-prob", "0", "--density", "24", "--guides", "-o", dest, *options)
                return dest.read_bytes()

            default = run("default.svg")
            self.assertEqual(default, run("diameter.svg", "--snap-type", "center",
                                          "--slot-snap-type", "diameter"))
            paths = []
            for mode in ("tip", "corner"):
                svg = run(f"{mode}.svg", "--slot-snap-type", mode)
                root = ET.fromstring(svg)
                meta = root.find("{*}metadata")
                self.assertEqual(meta.get("slotSnapType"), mode)
                self.assertEqual(meta.get("cutoutSnap"), mode)
                mark = root.find(f".//*[@id='cutout-{mode}']")
                for axis in ("X", "Y"):
                    self.assertEqual(mark.get("c" + axis.lower()), meta.get("cutout" + axis))
                    if mode == "tip":
                        self.assertEqual(meta.get("cutoutTip" + axis), meta.get("cutout" + axis))
                if mode == "tip":
                    self.assertIsNone(root.find(".//*[@id='cutout-tip-line']"))
                paths.append(root.find(".//{*}path").get("d").split(" Z M "))
            self.assertEqual(paths[0][0], paths[1][0])
            self.assertNotEqual(paths[0][1], paths[1][1])

    def test_reject_old_slot_snap_names(self):
        for mode in ("center", "rectangle", "adaptive"):
            with self.subTest(mode=mode), redirect_stderr(StringIO()), self.assertRaises(SystemExit):
                parser().parse_args(["--slot-snap-type", mode])

    def test_default_and_explicit_rotation(self):
        with tempfile.TemporaryDirectory() as temp:
            def run(name, *options):
                dest = Path(temp) / name
                self.run_cli("gen-xylemical-svg", "--seed", "15", "-o", dest, *options)
                return dest.read_bytes()

            default = run("default.svg")
            self.assertEqual(default, run("ccw.svg", "--grid-size", "13x13",
                                          "--r-type", "grid-perfect", "--rotation-direction", "ccw"))
            clockwise = ET.fromstring(run("cw.svg", "--rotation-direction", "cw"))
            self.assertEqual(clockwise.find("{*}metadata").get("rotationDirection"), "cw")
            counterclockwise = ET.fromstring(default)
            self.assertEqual(counterclockwise.find("{*}metadata").get("rotationDirection"), "ccw")
            def contacts(root):
                return {(s.get("x"), s.get("y")) for s in root.findall(".//{*}snap")}
            self.assertNotEqual(contacts(clockwise), contacts(counterclockwise))

    def test_batch_and_module_reproduce_same_svg(self):
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp) / "out"
            opts = ["--grid-type", "triangle", "--stroke", "--unfill", "--guides"]
            self.run_cli("gen-xylemical-svg", "--seed", "0", "--count", "2", "-o", out, *opts)
            self.assertEqual(sorted(f.name for f in out.iterdir()),
                             ["xylemical-0.svg", "xylemical-1.svg"])
            dest = out / "sample.svg"
            self.run_cli("-m", "gen_xylemical_svg", "--out", dest, "--seed", "1", *opts)
            self.assertEqual(dest.read_bytes(), (out / "xylemical-1.svg").read_bytes())
            svg = ET.parse(dest)
            self.assertEqual(svg.find("{*}metadata").get("seed"), "1")
            self.assertEqual(svg.find("{*}metadata").get("grid"), "triangle")
            path = svg.find(".//{*}path")
            self.assertEqual(path.get("fill"), "none")
            self.assertEqual(path.get("stroke-width"), "1.8")
            self.assertIsNotNone(svg.find(".//*[@id='guides']"))

    def test_auto_seed_and_named_batch(self):
        with tempfile.TemporaryDirectory() as temp, redirect_stdout(StringIO()):
            out = Path(temp)
            self.assertEqual(main(["--out", str(out / "glyph.svg"), "--count", "2"]), 0)
            seeds = []
            for dest in out.glob("*.svg"):
                svg = ET.parse(dest)
                seed = int(svg.find("{*}metadata").get("seed"))
                seeds.append(seed)
                self.assertEqual(dest.name, f"glyph-{seed}.svg")
                self.assertIsNone(svg.find(".//*[@id='guides']"))
            self.assertEqual(len(seeds), 2)
            self.assertEqual(sorted(seeds), [0, 1])

    def test_default_increment_and_path_only_output(self):
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp)
            (out / "xylemical-1.svg").write_text("keep")
            output = self.run_cli("gen-xylemical-svg", "--count", "2", "-o", out,
                                  "--snap-type", "edge", "--r-ratio-type", "supergolden",
                                  "--r-type", "grid-perfect")
            self.assertEqual(output.splitlines(), [str(out / f"xylemical-{i}.svg") for i in (0, 2)])
            self.assertEqual((out / "xylemical-1.svg").read_text(), "keep")
            meta = ET.parse(out / "xylemical-2.svg").find("{*}metadata")
            self.assertEqual(meta.get("seed"), "2")
            self.assertEqual(meta.get("rType"), "grid-perfect")
            self.assertEqual(meta.get("ratioType"), "supergolden")
            self.assertEqual(meta.get("snapType"), "edge")

    def test_cross_prob_percent_and_turn_correction(self):
        with tempfile.TemporaryDirectory() as temp, redirect_stdout(StringIO()):
            def sample(value):
                dest = Path(temp) / f"glyph-{value}.svg"
                args = ["--r-max-percent", "25", "--grid-size", "17x17", "--guides", "--grid-type", "triangle",
                        "--ratio-type", "prime", "--rotation-direction", "cw", "--r-ratio-array", "0 1 2 3 4 5",
                        "--center-line-mode", "all", "--snap-type", "center", "--density", "24", "--seed", "14", "-o", str(dest)]
                if value is not None:
                    args.extend(["--cross-prob", value])
                self.assertEqual(main(args), 0)
                return dest.read_bytes()

            svg = sample("24")
            meta = ET.fromstring(svg).find("{*}metadata")
            self.assertEqual(meta.get("supplements"), "8")
            self.assertEqual(meta.get("supplementTargets"), "10")
            self.assertNotIn("supplementLimits", meta.attrib)
            self.assertEqual(len(meta.findall("{*}snap")), 2)
            self.assertEqual(sample(None), sample("62"))
            fractional = sample("0.24")
            self.assertNotEqual(svg, fractional)
            self.assertFalse(ET.fromstring(sample("0")).findall(".//{*}snap"))
            self.assertTrue(ET.fromstring(sample("100")).findall(".//{*}snap"))

    def test_modes_skip_collisions_and_preserve_contents(self):
        with tempfile.TemporaryDirectory() as temp, redirect_stdout(StringIO()):
            out = Path(temp)
            existing = out / "xylemical-10.svg"
            existing.write_text("keep")
            args = ["--grid-size", "15x22", "--count", "2", "--out", temp]
            main(["--seed", "increment", "10", *args])
            main(["--seed", "decrement", "10", *args])
            with patch("gen_xylemical_svg.cli.secrets.randbits", side_effect=[10, 21, 21, 35]):
                main(["--seed", "random", *args])
            self.assertEqual(existing.read_text(), "keep")
            self.assertEqual(len(list(out.glob("*.svg"))), 7)
            for seed in (11, 12, 9, 8, 21, 35):
                root = ET.parse(out / f"xylemical-{seed}.svg")
                self.assertEqual(root.find("{*}metadata").get("seed"), str(seed))

    def test_fixed_output_and_fixed_seed_do_not_overwrite(self):
        with tempfile.TemporaryDirectory() as temp, redirect_stdout(StringIO()):
            out = Path(temp)
            for dest in (out / "mark.svg", out / "xylemical-42.svg"):
                dest.write_text("keep")
                main(["--seed", "42", "-o", str(out if dest.name.startswith("xylemical") else dest)])
                self.assertEqual(dest.read_text(), "keep")
                root = ET.parse(out / f"{dest.stem}-1.svg")
                self.assertEqual(root.find("{*}metadata").get("seed"), "42")

    def test_background_covers_viewbox_and_can_be_omitted(self):
        with tempfile.TemporaryDirectory() as temp:
            def render(name, *args):
                dest = Path(temp) / name
                self.run_cli("gen-xylemical-svg", "--seed", "0", "-o", dest, *args)
                return ET.parse(dest).getroot()

            for flags in ((), ("--stroke", "--unfill", "--guides", "--margin", "27")):
                with self.subTest(flags=flags):
                    white = render("white.svg", *flags)
                    clear = render("clear.svg", *flags, "--no-background", "--density", "15")
                    self.assertEqual(white.find("{*}metadata").get("candidates"), "25")
                    rect = white.find("{*}rect[@id='background']")
                    self.assertEqual(rect.get("fill"), "#fff")
                    self.assertEqual([rect.get(k) for k in ("x", "y", "width", "height")],
                                     white.get("viewBox").split())
                    self.assertLess(list(white).index(rect), list(white).index(white.find("*[@id='body']")))
                    self.assertIsNone(clear.find("*[@id='background']"))
                    white.remove(rect)
                    self.assertEqual(ET.tostring(white), ET.tostring(clear))

    def test_independent_fill_and_stroke(self):
        with tempfile.TemporaryDirectory() as temp, redirect_stdout(StringIO()):
            paths = set()
            for unfill in (True, False):
                for stroke in (True, False):
                    out = Path(temp) / f"{unfill}-{stroke}.svg"
                    flags = (["--unfill"] if unfill else []) + (["--stroke"] if stroke else [])
                    main(["--seed", "4", *flags, "--stroke-width", "3.25", "-o", str(out)])
                    path = ET.parse(out).find(".//{*}path")
                    self.assertEqual(path.get("fill") == "none", unfill)
                    self.assertEqual(path.get("stroke") == "none", not stroke)
                    self.assertEqual(path.get("stroke-width"), "3.25" if stroke else None)
                    self.assertNotIn("fill-rule", path.attrib)
                    paths.add(path.get("d"))
            self.assertEqual(len(paths), 1)
            out = Path(temp) / "default.svg"
            main(["--seed", "4", "-o", str(out)])
            default = ET.parse(out).find(".//{*}path")
            self.assertEqual(default.get("stroke"), "none")
            self.assertNotEqual(default.get("fill"), "none")

    def test_reject_percent_suffixes(self):
        with tempfile.TemporaryDirectory() as out, redirect_stderr(StringIO()):
            for flag in ("--pair-min-percent", "--r-max-percent", "--cross-prob", "--slot-prob", "--bump-prob", "--density",
                         "--grid-step", "--r-scale", "--margin", "--stroke-width",
                         "--count", "--seed"):
                with self.subTest(flag=flag), self.assertRaises(SystemExit) as error:
                    main([flag, "24%", "-o", out])
                self.assertEqual(error.exception.code, 2)
            self.assertFalse(list(Path(out).iterdir()))

    def test_reject_bad_parameters(self):
        for flag, value in [("--grid", "15x22"), ("--grid-size", "5"), ("--grid-size", "1x10"),
                            ("--grid-mode", "invalid"), ("--pair-min-percent", "-1"), ("--pair-min-percent", "101"),
                            ("--array-ratio-array", "0 2 3 4 5 7"),
                            ("--euler-bias", "1"), ("--r-divisor", "chromatic"),
                            ("--chromatic-mapping", "direct"), ("--chromatic-mapping", "frequency"),
                            ("--r-mapping", "frequency"), ("--r-mapping", "string-length"), ("--r-cycle-ratio", "6"),
                            ("--rotation-direction", "inward"), ("--slot-snap-type", "invalid"),
                            ("--slot-type", "invalid"), ("--no-background", "off"),
                            ("--r-type", "invalid"), ("--ratio-type", "invalid"), ("--snap-type", "invalid"),
                            ("--seed", "invalid"), ("--count", "0"), ("--fill-rule", "stroke"),
                            ("--stroke", "on"), ("--unfill", "off"), ("--fill", "off"), ("--stroke-width", "nan"),
                            ("--stroke-width", "-1"), ("--stroke-width", "inf"),
                            ("--margin", "-1"), ("--density", "0.1"), ("--density", "101"),
                            ("--slot-prob", "-1"), ("--slot-prob", "101"), ("--slot-prob", "nan"),
                            ("--bump-prob", "-1"), ("--bump-prob", "100.01"), ("--bump-prob", "inf"),
                            ("--r-max-percent", "0"), ("--r-max-percent", "-1"),
                            ("--r-max-percent", "100.1"), ("--r-max-percent", "nan"),
                            ("--r-max-percent", "inf"), ("--r-scale", "nan"), ("--r-scale", "0"),
                            ("--r-scale", "-1"), ("--r-multiplier", "1"), ("--grid-step", "0"),
                            ("--grid-step", "inf"), ("--cross-prob", "100.01"), ("--cross-prob", "-1"),
                            ("--cross-prob", "nan"), ("--cross-prob", "24%%"), ("--cross-prob", "inf")]:
            with self.subTest(flag=flag, value=value), redirect_stderr(StringIO()), tempfile.TemporaryDirectory() as out:
                with self.assertRaises(SystemExit) as error:
                    main([flag, value, "-o", out])
                self.assertEqual(error.exception.code, 2)
