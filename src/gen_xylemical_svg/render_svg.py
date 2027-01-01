"""SVG compound paths with optional construction geometry."""

from __future__ import annotations

from math import degrees, isfinite, pi, sqrt
from xml.etree import ElementTree as ET

from .geometry import CW, Line, Segment, Vec, bounds
from .layout import Layout

SITE_ARM = .15
SITE_STROKE = .045


def number(x: float) -> str:
    if not isfinite(x):
        raise ValueError("Non-finite SVG coordinate")
    return repr(float(x)).removesuffix(".0") if x else "0"


def point(p: Vec) -> str:
    return f"{number(p.x)} {number(p.y)}"


def path_data(path: list[Segment]) -> str:
    parts = [f"M {point(path[0].start)}"]
    for segment in path:
        if isinstance(segment, Line):
            parts.append(f"L {point(segment.end)}")
        else:
            for arc in segment.svg_parts():
                r = number(arc.circle.radius)
                large, sweep = arc.flags
                parts.append(f"A {r} {r} 0 {large} {sweep} {point(arc.end)}")
    return " ".join(parts) + " Z"


def _guides(svg: ET.Element, layout: Layout, marker: float) -> None:
    step = layout.grid.step
    layer = ET.SubElement(svg, "g", id="guides", fill="none")

    def group(name, color, width, opacity):
        return ET.SubElement(layer, "g", id=name, stroke=color,
                             opacity=number(opacity), **{"stroke-width": number(step * width)})

    def line(parent, edge):
        return ET.SubElement(parent, "line", x1=number(edge.start.x), y1=number(edge.start.y),
                             x2=number(edge.end.x), y2=number(edge.end.y))

    def circle(parent, c, r):
        return ET.SubElement(parent, "circle", cx=number(c.x), cy=number(c.y), r=number(r))

    nest = layout.grid.nest
    if nest is None:
        grid = group("grid", "#6b8ea3", 0.018, 0.55)
        for edge in layout.grid.lines():
            line(grid, edge)
    else:
        symbol = ET.SubElement(ET.SubElement(layer, "defs"), "g", id="snap-site")
        arm = step * SITE_ARM
        if layout.grid.kind == "square":
            line(symbol, Line(Vec(-arm, 0), Vec(arm, 0)))
            line(symbol, Line(Vec(0, -arm), Vec(0, arm)))
        else:
            for direction in (Vec(0, 1), Vec(-sqrt(3) / 2, -.5), Vec(sqrt(3) / 2, -.5)):
                line(symbol, Line(Vec(0, 0), direction * arm))
        grid = group("grid", "#6b8ea3", SITE_STROKE, .9)
        grid.set("stroke-linecap", "round")
        grid.set("xmlns:xlink", "http://www.w3.org/1999/xlink")
        for site in nest.sites:
            ET.SubElement(grid, "use", x=number(site.x), y=number(site.y),
                          **{"xlink:href": "#snap-site"})
    centers = group("centers", "#428fa2", 0.023, 1)
    refs = layout.line_snaps
    hole = layout.cutout
    opening = layout.open_slot
    slot = opening or hole
    all_pegs = layout.pegs + (list(hole.pegs) if hole else [])
    targets = {ref.target for ref in refs}
    alignments = {ref.alignment: ref for ref in refs if ref.alignment is not None}
    if slot:
        node = line(centers, slot.axis)
        node.set("id", "slot-axis")
        node.set("stroke", "#ba60d9")
        node.set("stroke-width", number(step * .055))
    for k, ref in enumerate(refs):
        edge = Line(all_pegs[ref.start].center, all_pegs[ref.end].center)
        reference = line(centers, edge)
        reference.set("id", "snap-line" if not k else f"snap-line-{k}")
        reference.set("stroke", "#ed8b00")
        reference.set("stroke-width", number(step * .065))
    if layout.grid.center_line_mode != "all" and refs:
        origin = circle(layer, all_pegs[refs[0].start].center, marker * 1.5)
        origin.attrib.update(id="radial-origin", fill="#ed8b00")
    if layout.extension:
        first = layout.extension.first
        bump = group("bump-guides", "#22b880", .065, 1)
        line(bump, layout.edge(first - 1)).set("id", "bump-approach")
        circle(bump, layout.arc(first).end, marker * 1.5).set("id", "bump-contact")
    if slot:
        construction = group("cutout-guides", "#ba60d9", .065, 1)
        tangent = layout.edge(slot.anchors[0])
        line(construction, tangent).set("id", "cutout-tangent")
        normal = line(construction, slot.perpendicular)
        normal.set("id", "cutout-normal")
        normal.set("stroke-dasharray", number(step * .18))
        target = slot.perpendicular.end
        if layout.grid.slot_snap_type == "corner":
            line(construction, Line(target, slot.contact)).set("id", "cutout-side-extension")
            circle(construction, target, marker * 1.5).set("id", "cutout-corner")
            line(construction, Line(target, slot.tip)).set("id", "cutout-tip-line")
            circle(construction, slot.tip, marker * .7).set("id", "cutout-tip")
        else:
            circle(construction, slot.tip, marker * 1.5).set("id", "cutout-tip")
        if layout.grid.slot_snap_type == "diameter":
            origin = slot.perpendicular.start
            wall = origin + slot.perpendicular.tangent(origin) * (2 * slot.bridge_radius)
            diameter = line(construction, Line(origin, wall))
            diameter.set("id", "slot-bridge-diameter")
            diameter.set("stroke", "#6c52e3")
            circle(construction, wall, marker).set("id", "slot-near-wall")
        if opening:
            line(construction, layout.edge(opening.indices[-1])).set("id", "slot-tangent-end")
            mouth = line(construction, opening.mouth)
            mouth.set("id", "slot-mouth")
            mouth.set("stroke-dasharray", number(step * .18))
            for i in opening.indices[:-1]:
                line(construction, layout.edge(i)).set("id", f"slot-wall-{i}")
    pegs = group("pegs", "#009eaa", 0.035, 1)
    for i, peg in enumerate(all_pegs):
        node = circle(pegs, peg.center, peg.radius)
        if i in targets:
            node.set("stroke", "#ed8b00")
            if layout.extension and i == layout.extension.snap:
                node.set("id", "bump-snap")
        elif i in alignments:
            node.set("id", f"alignment-{i}")
            node.set("stroke", "#2764d6")
            anchor = alignments[i].alignment_anchor
            if anchor is not None:
                dot = circle(layer, anchor, marker * 1.5)
                dot.set("id", f"alignment-anchor-{i}")
                dot.set("fill", "#2764d6")
        elif i in layout.supplements:
            node.set("stroke", "#dd458e")
        elif opening and i in (opening.inner_bend, opening.outer_bend):
            if i == opening.inner_bend:
                node.set("id", "slot-inner-bend")
                node.set("stroke", "#6c52e3")
            else:
                node.set("id", "slot-outer-bend")
                node.set("stroke", "#b039c6")
            node.set("stroke-width", number(step * .065))
        elif i >= len(layout.pegs) or (opening and i in opening.indices):
            node.set("stroke", "#ba60d9")
        elif layout.extension and layout.extension.first <= i < layout.extension.snap:
            node.set("stroke", "#22b880")
            node.set("id", "bump-shoulder" if i == layout.extension.first else "bump-tip")
    for k, ref in enumerate(refs):
        p = ref.point
        label = "snap-point" if not k else f"snap-point-{k}"
        ET.SubElement(layer, "rect", id=label, fill="#ed8b00",
                      x=number(p.x - marker), y=number(p.y - marker),
                      width=number(2 * marker), height=number(2 * marker))
    contacts = ET.SubElement(layer, "g", id="contacts", fill="#ff552d")
    for segment in layout.path + (hole.path if hole else []):
        circle(contacts, segment.start, marker)
    resized = layout.resized_pegs
    if resized:
        originals = group("original-pegs", "#397fff", .05, 1)
        for i, original, anchor in resized:
            outline = circle(originals, original.center, original.radius)
            outline.set("id", f"original-peg-{i}")
            outline.set("stroke-dasharray", f"{number(step * .2)} {number(step * .12)}")
            dot = circle(originals, anchor, marker * .7)
            dot.set("id", f"original-snap-{i}")
            dot.set("fill", "#fff")


def render_svg(layout: Layout, seed: int, margin: float = 18,
               *, stroke: bool = False, fill: bool = True, stroke_width: float = 1.8,
               guides: bool = False, background: bool = True) -> str:
    if not isfinite(stroke_width) or stroke_width < 0:
        raise ValueError("Stroke width must be finite and nonnegative")
    grid = layout.grid
    marker = grid.step * 0.088 if guides else 0
    # The odd column extends half a step below the even columns.
    bottom = max(grid.point(i, grid.rows - 1).y for i in (0, 1))
    boxes = [(0, 0, grid.point(grid.cols - 1, 0).x, bottom)]
    visible_pegs = layout.pegs
    if guides:
        visible_pegs = visible_pegs + [peg for _, peg, _ in layout.resized_pegs]
        if layout.open_slot:
            boxes.append(bounds(layout.open_slot.axis))
    for peg in visible_pegs:
        c, r = peg.center, peg.radius
        boxes.append((c.x - r, c.y - r, c.x + r, c.y + r))
    boxes.extend(map(bounds, layout.path))
    site_pad = grid.step * (SITE_ARM + SITE_STROKE / 2) if guides and grid.nest is not None else 0
    pad = margin + max(stroke_width / 2 if stroke else 0, marker, site_pad)
    x = min(b[0] for b in boxes) - pad
    y = min(b[1] for b in boxes) - pad
    width = max(b[2] for b in boxes) + pad - x
    height = max(b[3] for b in boxes) + pad - y
    svg = ET.Element("svg", xmlns="http://www.w3.org/2000/svg", width=number(width),
                     height=number(height), viewBox=" ".join(map(number, (x, y, width, height))))
    count = len(layout.pegs) + (2 if layout.cutout else 0)
    metadata = ET.SubElement(svg, "metadata", seed=str(seed), grid=grid.kind,
                             pegs=str(count), active=str(count), rType=grid.r_type,
                             ratioType=grid.r_ratio_type, snapType=grid.snap_type,
                             ratioArray=" ".join(map(str, grid.r_ratio_array)),
                             maxRPercent=number(grid.max_r_percent), radiusUnit=number(grid.radius),
                             radiusRatios=" ".join(map(number, grid.ratios)),
                             slotSnapType=grid.slot_snap_type,
                             axialTangents="true" if grid.axial_tangents else "false",
                             rotationDirection="cw" if layout.outer_turn == CW else "ccw")
    if grid.r_ratio_type == "chromatic":
        metadata.set("cycleRatio", number(grid.r_cycle_ratio))
    metadata.set("radiusMapping", grid.r_mapping)
    if grid.center_line_mode != "all":
        metadata.set("centerLineMode", grid.center_line_mode)
        if layout.line_snap:
            metadata.set("radialOrigin", str(layout.line_snap.start))
    if grid.nest is not None:
        metadata.attrib.update(gridMode=grid.mode, gridSites=str(len(grid.nest.sites)),
                               gridBlocks=str(len(grid.nest.blocks)))
    if grid.horizontal_pair:
        metadata.set("horizontalPair", grid.horizontal_pair)
        metadata.set("pairMinPercent", number(grid.pair_min_percent))
    if layout.candidate_count:
        metadata.set("candidates", str(layout.candidate_count))
        metadata.set("foundation", str(len(layout.grid_snaps)))
    if grid.supplement_snap_type != "tangent":
        metadata.set("supplementSnapType", grid.supplement_snap_type)
    if layout.supplements:
        metadata.set("supplements", " ".join(map(str, layout.supplements)))
        metadata.set("supplementTargets", " ".join(map(str, layout.supplement_targets)))
    if layout.extension:
        metadata.attrib.update(extension=layout.extension.kind,
                               extensionStart=str(layout.extension.first),
                               bumpSnap=str(layout.extension.snap))
    for k, ref in enumerate(layout.line_snaps):
        if k == 0:
            metadata.attrib.update(snapStart=str(ref.start), snapEnd=str(ref.end),
                                   snapTarget=str(ref.target))
        snap = ET.SubElement(metadata, "snap", start=str(ref.start), end=str(ref.end),
                             target=str(ref.target), x=number(ref.point.x), y=number(ref.point.y),
                             axial="true" if ref.axial else "false")
        if ref.alignment is not None:
            snap.set("alignment", str(ref.alignment))
            if ref.alignment_anchor is not None:
                snap.attrib.update(anchorX=number(ref.alignment_anchor.x),
                                   anchorY=number(ref.alignment_anchor.y))
    if background:
        ET.SubElement(svg, "rect", id="background", x=number(x), y=number(y),
                      width=number(width), height=number(height), fill="#fff")
    body = ET.SubElement(svg, "g", id="body")
    data = path_data(layout.path)
    slot = layout.open_slot or layout.cutout
    if grid.slot_type != "closed":
        metadata.set("slotMode", grid.slot_type)
        metadata.set("slotType", "open" if layout.open_slot else "closed" if slot else "none")
    if layout.open_slot:
        opening = layout.open_slot
        bend = layout.arc(opening.outer_bend)
        metadata.attrib.update(slotStart=str(opening.first), slotInnerBend=str(opening.inner_bend),
                               slotOuterBend=str(opening.outer_bend), slotCap=str(opening.cap),
                               slotTarget=str(opening.target), slotAngle=number(degrees(pi - bend.span)))
    if slot:
        i, j = slot.anchors
        if grid.slot_snap_type == "diameter":
            metadata.set("slotBridgeRadius", number(slot.bridge_radius))
        reference = layout.open_slot.reference if layout.open_slot else layout.edge(i)
        normal = slot.perpendicular
        metadata.attrib.update(cutoutStart=str(i), cutoutEnd=str(j),
                               cutoutRadiusSource=str(slot.radius_source),
                               cutoutEndpoint="start" if normal.start == reference.start else "end",
                               cutoutSnap="corner" if grid.slot_snap_type == "corner" else "tip",
                               cutoutX=number(normal.end.x), cutoutY=number(normal.end.y),
                               cutoutTipX=number(slot.tip.x), cutoutTipY=number(slot.tip.y))
    if layout.cutout:
        # SVG's default nonzero winding subtracts the reverse-oriented inner loop.
        data += " " + path_data(layout.cutout.path)
    style = {"fill": "#101010" if fill else "none", "stroke": "#101010" if stroke else "none"}
    if stroke:
        style["stroke-width"] = number(stroke_width)
    ET.SubElement(body, "path", d=data, **style)
    if guides:
        _guides(svg, layout, marker)
    ET.indent(svg)
    return ET.tostring(svg, encoding="unicode") + "\n"
