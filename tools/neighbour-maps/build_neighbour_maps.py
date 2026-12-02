#!/usr/bin/env python3
"""
Build the dynamic ACC NEIGHBOURS map of
EPWW/Plugins/TopSky/RADAR/TopSkyMaps.txt from the [AIRSPACE] and [POSITIONS]
sections of the EPWW ESE.

    pip install shapely pyproj
    python build_neighbour_maps.py EPWW-Sector.ese --maps TopSkyMaps.txt

The MAP:ACC NEIGHBOURS block is replaced in place and the NBR_* colours are
added to the definitions; nothing else in the file is touched.

Everything depends on the controllers online (FILTER_ID): a sector belongs to
the first position of its ESE OWNER list that is online.
- Boundaries: only between two neighbour sectors that both touch the EPWW FIR,
  out to REACH NM, and only while their owners differ. Colour = layer (APP
  yellow, ACC turquoise, Muenchen ACC pink, upper blue and 2 px wide); layers
  that share a boundary are drawn side by side. Dashed = the same sector with
  another lower limit (above an online APP sector).
- Labels: one stack per stretch of the FIR boundary, one entry per owner with
  its adjoining levels merged: "SECTOR (ID)", "FREQUENCY LEVELS". The lowest
  and the highest limit of a stack are left out (-285, 285-365, 365+).
  APP sectors have a label of their own while an APP position owns them.
"""
import argparse
import math
import re
import sys
from collections import defaultdict

import pyproj
import shapely
from shapely.geometry import LineString, MultiLineString, Point
from shapely.ops import polygonize, unary_union

NM = 1852.0
REACH = {"APP": 40, "ACC": 40, "ACC2": 40, "UAC": 50}   # NM from the FIR
LABEL_AT = {"APP": 9, "ACC": 17, "ACC2": 20, "UAC": 30}  # preferred NM from the FIR
LABEL_MAX = 58          # no label further out (NM)
LINE_GAP = 3.0          # NM between the two label lines
OFFSET = 0.45           # NM between boundaries drawn side by side
TOUCH = 0.5             # NM: a sector this close to the FIR touches it
TAIL = 9.0              # NM: shorter pieces away from the FIR boundary are dropped
MIN_STUB = 1.0          # NM: shorter leftovers are dropped
SIMPLIFY = 0.4          # NM
MIN_CELL = 220          # NM2: smaller cells are labelled only if the unit has no other


COLORS = {"APP": ("NBR_APP", (214, 190, 84)), "ACC": ("NBR_ACC", (84, 190, 190)),
          "ACC2": ("NBR_ACC2", (214, 122, 172)), "UAC": ("NBR_UAC", (112, 128, 255))}
SLOTS = ["UAC", "ACC", "APP", "ACC2"]      # side-by-side order
MAP_NAME, FOLDER = "ACC NEIGHBOURS", "ACC SECTORS"
COLORDEF_AFTER = "COLORDEF:ACC_NBR_TMA"
PITCH, HALF = 27, 6     # px between stack entries / half the distance of their two lines

# (regex on the ESE sector name, map, layer, label). First match wins; no
# match = not drawn (FIS, technical and 660+ sectors).
RULES = [
    (r"EDWW·EDAH·", "BERLIN_APP", "APP", "EDAH"),
    (r"EDWW·EDWW(DBAN|DBAS)\d", "BERLIN_APP", "APP", r"\1"),
    (r"EDWW·EDWW(DBDN|DBDS)", "BERLIN_APP", "APP", r"\1"),
    (r"EDWW·EDWW(MAR|MRZ|FLG)\d", "BREMEN_ACC", "ACC", r"\1"),
    (r"EDMM·EDMMSAS", "MUENCHEN_ACC", "APP", "SAS"),
    (r"EDMM·EDMMMEI", "MUENCHEN_ACC", "ACC2", "MEI"),
    (r"ED..·EDUU(OSE|HVL|SPE)(\d)2", "RHEIN_UAC", "UAC", r"\1\2"),
    (r"LKAA·LKPR_HDO", "LKAA_CTR", "APP", "LKPR"),
    (r"LKAA·(LKMT|MT)_", "LKAA_CTR", "APP", "LKMT"),
    (r"LKAA·(NL|SL)(_PART\d)?·", "LKAA_CTR", "ACC", r"\1"),
    (r"LKAA·(NU|SU)·", "LKAA_CTR", "UAC", r"\1"),
    (r"LZBB·LZTT_TMA4·100|LZBB·LZTT_TMA3·", "LZBB_CTR", "APP", "LZTT"),
    (r"LZBB·(CTR|EAST|EAST PART1)·(080|135)", "LZBB_CTR", "ACC", "LZBB"),
    (r"LZBB·(CTR|EAST)·305", "LZBB_CTR", "UAC", "LZBB U"),
    (r"UKLV·(UKLL|UKLU)_TMA", "UKLV_CTR", "APP", r"\1"),
    (r"UKLV·UKLV_FIR", "UKLV_CTR", "ACC", "UKLV"),
    (r"UMMV·UMBB TMA", "UMMV_CTR", "APP", "UMBB"),
    (r"UMMV·UMMG TMA", "UMMV_CTR", "APP", "UMMG"),
    (r"UMMV·UMMV W \(LWR", "UMMV_CTR", "ACC", "UMMV W"),
    (r"UMMV·UMMV W·", "UMMV_CTR", "UAC", "UMMV N"),
    (r"EYVL·ACC-EAST E", "EYVL_CTR", "ACC", "EYVL E"),
    (r"EYVL·ACC-EAST (L|M)", "EYVL_CTR", "ACC", r"EYVL \1"),
    (r"EYVL·ACC-EAST U", "EYVL_CTR", "UAC", "EYVL U"),
    (r"UMKK·KALININGRAD TMA", "UMKK_CTR", "APP", "UMKA"),
    (r"UMKK·KALININGRAD ACC EAST", "UMKK_CTR", "ACC", "UMKK E"),
    (r"UMKK·KALININGRAD ACC W", "UMKK_CTR", "ACC", "UMKK W"),
    (r"(ESAA|EKDK)·EKRN TMA", "MALMO_ACC", "APP", "EKRN"),
    (r"ESAA·ESMM L-", "MALMO_ACC", "APP", "ESMM L"),
    (r"ESAA·ESMM (7|8)-", "MALMO_ACC", "ACC", r"ESMM \1"),
    (r"ESAA·ESMM (6|9)-", "MALMO_ACC", "UAC", r"ESMM \1"),
]

CRS = "+proj=aeqd +lat_0=52.2 +lon_0=19.2 +datum=WGS84"
FWD = pyproj.Transformer.from_crs("EPSG:4326", CRS, always_xy=True)
INV = pyproj.Transformer.from_crs(CRS, "EPSG:4326", always_xy=True)


def dd(s):
    r = s[1:].split(".")
    v = int(r[0]) + int(r[1]) / 60 + float(r[2] + "." + r[3]) / 3600
    return -v if s[0] in "SW" else v


def dms(v, pos, neg):
    ms = round(abs(v) * 3_600_000)
    d, r = divmod(ms, 3_600_000)
    m, r = divmod(r, 60_000)
    s, f = divmod(r, 1000)
    return f"{pos if v >= 0 else neg}{d:03d}.{m:02d}.{s:02d}.{f:03d}"


def fmt(x, y):
    lon, lat = INV.transform(x, y)
    return f"{dms(lat, 'N', 'S')}:{dms(lon, 'E', 'W')}"


def load(path):
    lines, sectors, positions = {}, [], {}
    part = cur = sec = None
    for row in open(path, encoding="cp1252").read().splitlines():
        if row.startswith("["):
            part = row
            continue
        key, _, val = row.partition(":")
        if part == "[POSITIONS]":
            p = row.split(":")
            if len(p) > 6:
                positions.setdefault(p[3], (p[0], p[2]))
        elif part == "[AIRSPACE]":
            if key == "SECTORLINE":
                cur, sec = lines.setdefault(val.split(":")[0], []), None
            elif key == "COORD" and cur is not None:
                lat, lon = val.split(":")[:2]
                x, y = FWD.transform(dd(lon), dd(lat))
                cur.append((round(x), round(y)))
            elif key == "SECTOR":
                name, lo, hi = val.split(":")[:3]
                sec = dict(name=name, lo=int(lo) // 100, hi=int(hi) // 100, own=[], border=[])
                sectors.append(sec)
                cur = None
            elif key == "OWNER" and sec:
                sec["own"] = val.split(":")
            elif key == "BORDER" and sec:
                sec["border"] = [b for b in val.split(":") if b]
    for s in sectors:
        ls = [LineString(lines[b]) for b in s["border"] if len(lines.get(b, [])) > 1]
        s["poly"] = unary_union(list(polygonize(unary_union(ls)))) if ls else None
    return sectors, positions


def classify(name):
    for rx, mp, layer, label in RULES:
        m = re.match(rx, name)
        if m:
            return mp, layer, m.expand(label) if "\\" in label else label
    return None


def merge_bands(bands):
    out = []
    for lo, hi in sorted(bands):
        if out and lo <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], hi))
        else:
            out.append((lo, hi))
    return tuple(out)


def overlap(a, b):
    return any(l1 < h2 and l2 < h1 for l1, h1 in a for l2, h2 in b)


def parts(g):
    if g is None or g.is_empty:
        return []
    if isinstance(g, LineString):
        return [g] if g.length > 0 else []
    return [p for c in getattr(g, "geoms", []) for p in parts(c)]


def polys(g):
    return [p for p in getattr(g, "geoms", [g]) if p.geom_type == "Polygon" and not p.is_empty]


def short_id(i):
    """EDUY -> UY, LKAU -> AU; three-letter IDs stay as they are."""
    return i[2:] if re.fullmatch(r"(ED|EK|ES|EY|LK|LZ|UK|UM)[A-Z0-9]{2}", i) else i


def is_app(pid, positions):
    return positions[pid][0].rsplit("_", 1)[-1] in ("APP", "DEP", "TWR")


def flt(online=(), off=()):
    """FILTER_ID line: every item of `online` (tuples = alternatives), nobody of `off`."""
    items = ["|".join(sorted(x)) if not isinstance(x, str) else x for x in online]
    on = ",".join(items) or "*"
    no = "|".join(sorted(set(off))) or "*"
    return f"FILTER_ID:*:*:{on}:{no}"


TIER = {"APP": "APP", "ACC": "ACC", "ACC2": "ACC", "UAC": "UAC"}


def prepare(sectors, positions):
    fir = unary_union([s["poly"] for s in sectors
                       if s["name"].startswith("EPWW") and s["poly"] is not None])
    fir = max(polys(fir.buffer(50).buffer(-50)), key=lambda g: g.area)
    fir = shapely.Polygon(fir.exterior)
    touching, skipped = [], []
    for s in sectors:
        if s["name"].startswith("EPWW") or s["poly"] is None:
            continue
        c = classify(s["name"])
        if not c:
            skipped.append(s["name"])
            continue
        if s["poly"].distance(fir) > TOUCH * NM:
            continue
        s["map"], s["layer"], s["unit"] = c
        s["own"] = [o for o in s["own"] if o in positions]
        s["app"] = [o for o in s["own"] if is_app(o, positions)]
        s["band"] = ((s["lo"], s["hi"]),)
        touching.append(s)
    for s in touching:
        shapely.prepare(s["poly"])
    return fir, touching, skipped


def owners(s):
    """Positions that count as owners of a boundary / label of this sector."""
    return s["app"] if s["layer"] == "APP" and s["app"] else s["own"]


def edge_rules(left, right):
    """[(layer, style, FILTER_ID line)] of the boundary between two sector sets."""
    rules = set()
    # an APP sector without an APP position of its own belongs to the ACC
    left, right = ([s for s in side if s["layer"] != "APP" or s["app"]] for side in (left, right))
    for a_side, b_side in ((left, right), (right, left)):
        others = [x["band"][0] for x in b_side]
        for a in a_side:
            oa, tier = owners(a), TIER[a["layer"]]
            if not any(l < a["hi"] and a["lo"] < h for l, h in others):
                continue
            partners = [b for b in b_side if TIER[b["layer"]] == tier and overlap(a["band"], b["band"])]
            if a in b_side:
                continue
            if not partners:
                rules.add((a["layer"], "solid", flt([tuple(oa)])))
            for b in partners:
                ob = owners(b)
                if a["unit"] == b["unit"] and oa == ob:
                    levels = [merge_bands([(x["lo"], x["hi"]) for x in side if x["unit"] == a["unit"]])
                              for side in (a_side, b_side)]
                    if levels[0] != levels[1]:
                        app = {o for x in a_side + b_side if x["layer"] == "APP" for o in x["app"]}
                        if app:
                            rules.add((a["layer"], "dash", flt([tuple(oa), tuple(app)])))
                        elif a["layer"] == "APP":
                            rules.add((a["layer"], "dash", flt([tuple(oa)])))
                    continue
                if not set(oa) & set(ob):
                    rules.add((a["layer"], "solid", flt([tuple(oa)])))
                    continue
                for i, p in enumerate(oa):
                    need = [p]
                    if p in ob:
                        before = ob[:ob.index(p)]
                        if not before:
                            continue          # p owns the other side too
                        before = [x for x in before if x not in oa[:i]]
                        if not before:
                            continue
                        need.append(tuple(before))
                    rules.add((a["layer"], "solid", flt(need, oa[:i])))
    return rules


def build_lines(fir, touching):
    near = fir.buffer(max(REACH.values()) * NM)
    net = unary_union([s["poly"].boundary.intersection(near) for s in touching] + [fir.boundary])
    bykey, atoms_info = defaultdict(list), []
    for e in parts(net):
        if e.length < 1:
            continue
        a, m, b = (e.interpolate(f, normalized=True) for f in (0.49, 0.5, 0.51))
        dx, dy = b.x - a.x, b.y - a.y
        n = math.hypot(dx, dy) or 1
        sides = [Point(m.x - k * dy / n * 120, m.y + k * dx / n * 120) for k in (1, -1)]
        if any(fir.contains(p) for p in sides):
            continue
        left, right = ([s for s in touching if s["poly"].contains(p)] for p in sides)
        if not left or not right:
            continue
        rules = edge_rules(left, right)
        if rules:
            bykey[frozenset(rules)].append(e)
            atoms_info.append((e, left, right, rules))
    stubs = []
    for key, ls in bykey.items():
        g = shapely.line_merge(MultiLineString(ls)) if len(ls) > 1 else ls[0]
        stubs += [(key, x) for x in parts(g)]
    frontier = fir.buffer(TOUCH * NM)

    def connected(chosen):
        keep, grown, covered = set(), True, frontier
        while grown:
            grown = False
            for k in chosen:
                g = stubs[k][1]
                if k not in keep and g.distance(covered) < 30 and g.intersection(near).length > 0:
                    keep.add(k)
                    grown = True
            covered = unary_union([frontier] + [stubs[k][1].buffer(20) for k in keep])
        return keep

    # every layer has to reach the FIR boundary by itself
    reached = {l: connected([k for k, (key, _) in enumerate(stubs)
                             if any(x == l and st == "solid" for x, st, _ in key)]) for l in COLORS}
    keep = set().union(*reached.values()) | {k for k, (_, g) in enumerate(stubs) if g.distance(frontier) < 30}
    # a short tail further out than the boundary it continues would stay alone
    # while that boundary is hidden
    drawn = fir.buffer(min(REACH.values()) * NM)
    keep = {k for k in keep if stubs[k][1].intersection(drawn).length > TAIL * NM or
            stubs[k][1].distance(frontier) < 30}
    reach = {l: fir.buffer(r * NM) for l, r in REACH.items()}
    draw = defaultdict(list)              # (layer, style, filter) -> [LineString]
    for k in sorted(keep):
        key, g = stubs[k]
        colours = sorted({l for l, _, _ in key}, key=SLOTS.index)
        if Point(g.coords[0]).distance(fir) > Point(g.coords[-1]).distance(fir):
            g = g.reverse()
        g = g.simplify(SIMPLIFY * NM)
        for layer, style, f in key:
            if style == "solid" and k not in reached[layer]:
                continue
            off = (colours.index(layer) - (len(colours) - 1) / 2) * OFFSET * NM
            line = g if abs(off) < 1 else g.offset_curve(off, join_style="mitre", mitre_limit=3)
            for part in parts(line.intersection(reach[layer])):
                if part.length >= MIN_STUB * NM:
                    draw[(layer, style, f)].append(part)
    return draw, atoms_info


def build_stacks(fir, touching, draw):
    """Label stacks: one per stretch of the FIR boundary with the same ACC / UAC units."""
    zone = fir.buffer(LABEL_MAX * NM).difference(fir.buffer(2 * NM))
    main = [s for s in touching if s["layer"] != "APP"]
    apps = [s for s in touching if s["layer"] == "APP"]
    cells = defaultdict(list)
    for c in polygonize(unary_union([s["poly"].boundary.intersection(fir.buffer(80 * NM)) for s in main] +
                                    [fir.boundary, fir.buffer(80 * NM).boundary])):
        rp = c.representative_point()
        if fir.contains(rp):
            continue
        inside = sorted((s for s in main if s["poly"].contains(rp)), key=lambda s: s["lo"])
        if inside:
            cells[tuple(dict.fromkeys((s["map"], s["unit"]) for s in inside))].append((c, inside))
    stacks, stacked = [], defaultdict(list)
    for key, cs in cells.items():
        for area in polys(unary_union([c for c, _ in cs]).buffer(5).buffer(-5)):
            if area.distance(fir) > TOUCH * NM:
                continue
            spot = area.intersection(zone)
            shore = area.buffer(0.5 * NM).intersection(fir.boundary)
            if spot.area < MIN_CELL * NM * NM or shore.length < 6 * NM:
                continue
            inside = max((i for c, i in cs if c.intersects(area.buffer(-10))), key=len)
            layers = []
            for s in inside:
                if layers and layers[-1]["unit"] == s["unit"] and layers[-1]["own"] == owners(s):
                    layers[-1]["hi"] = max(layers[-1]["hi"], s["hi"])
                else:
                    layers.append(dict(unit=s["unit"], layer=s["layer"], lo=s["lo"], hi=s["hi"], own=owners(s)))
            # an APP sector below the whole stretch joins the stack (with its ACC owners)
            for unit in {a["unit"] for a in apps}:
                mine = [a for a in apps if a["unit"] == unit]
                cover = unary_union([a["poly"] for a in mine])
                if spot.intersection(cover).area > 0.9 * spot.area and max(a["hi"] for a in mine) <= layers[0]["lo"]:
                    most = max(mine, key=lambda a: a["poly"].intersection(spot).area)
                    layers.insert(0, dict(unit=unit, layer="APP", lo=min(a["lo"] for a in mine),
                                          hi=max(a["hi"] for a in mine), own=most["own"]))
                    stacked[unit].append(area)
            stacks.append(dict(layers=layers, spot=spot, n=1 + int(shore.length / NM > 130),
                               mid=shore.centroid, kind="stack", tier=1))
    by = defaultdict(list)
    for a in apps:
        by[a["unit"]].append(a)
    for unit, ss in by.items():
        for area in polys(unary_union([s["poly"] for s in ss]).buffer(5).buffer(-5)):
            mine = [s for s in ss if s["poly"].intersects(area.buffer(-10))]
            spot = area.intersection(zone)
            for done in stacked[unit]:
                spot = spot.difference(done)
            shore = area.buffer(0.5 * NM).intersection(fir.boundary)
            if spot.area < 20 * NM * NM or area.distance(fir) > TOUCH * NM:
                continue
            variants = defaultdict(list)
            for s in mine:
                variants[tuple(owners(s))].append(s)
            for own, vs in variants.items():
                vs = [v for v in vs if v["poly"].intersection(spot).area > 20 * NM * NM]
                if not vs or not any(o in vs[0]["app"] for o in own):
                    continue
                lo, hi = min(v["lo"] for v in vs), max(v["hi"] for v in vs)
                sp = unary_union([v["poly"] for v in vs]).intersection(spot)
                if sp.area < 20 * NM * NM:
                    continue
                stacks.append(dict(layers=[dict(unit=unit, layer="APP", lo=lo, hi=hi, own=list(own))], spot=sp,
                                   n=1, mid=shore.centroid if not shore.is_empty else sp.centroid, kind="app", tier=0))
    place(stacks, fir, unary_union([g for ls in draw.values() for g in ls]))
    return stacks


def join_names(units):
    def base(x):                          # HVL1 and HVL2 together are HVL
        m = re.fullmatch(r"([A-Z]{3})[12]", x)
        return m.group(1) if m and {m.group(1) + "1", m.group(1) + "2"} <= set(units) else x
    u = list(dict.fromkeys(base(x) for x in units))
    pre = {x.split(" ")[0] for x in u}
    if len(u) > 1 and len(pre) == 1 and " " in "".join(u):
        tails = [x.split(" ", 1)[1] for x in u if " " in x]
        return pre.pop() + ((" " + "+".join(tails)) if all(" " in x for x in u) else "")
    return "+".join(u)


def entries(stack, positions):
    """[(layer, filter, slot, name, text)] of all owner intervals of a stack."""
    ls, out = stack["layers"], []
    for p in dict.fromkeys(o for l in ls for o in l["own"]):
        for i in range(len(ls)):
            for j in range(i, len(ls)):
                if any(p not in l["own"] for l in ls[i:j + 1]):
                    break
                off = {o for l in ls[i:j + 1] for o in l["own"][:l["own"].index(p)]}
                need, ok = [p], True
                for k in (i - 1, j + 1):
                    if 0 <= k < len(ls) and p in ls[k]["own"]:
                        before = [o for o in ls[k]["own"][:ls[k]["own"].index(p)] if o not in off]
                        if not before:
                            ok = False
                            break
                        need.append(tuple(before))
                if not ok:
                    continue
                part = ls[i:j + 1]
                lo, hi = part[0]["lo"], part[-1]["hi"]
                if stack["kind"] == "app":
                    lv_text = f"{lo}-{hi}" if lo > 0 else f"-{hi}"
                else:
                    lv_text = ("" if i == 0 and j == len(ls) - 1 else f"-{hi}" if i == 0
                               else f"{lo}+" if j == len(ls) - 1 else f"{lo}-{hi}")
                colour = next((l["layer"] for l in part if l["layer"] != "APP"), "APP")
                if colour == "APP" and not is_app(p, positions):
                    colour = "ACC2" if p.startswith("EDM") else "ACC"
                named = [l for l in part if l["layer"] != "APP"] or part    # an ACC that also works the APP
                name = f"{join_names([l['unit'] for l in reversed(named)])} ({short_id(p)})"
                slot = len(ls) - 1 - (i + j) / 2          # 0 = top
                out.append((colour, flt(need, off), slot, name, f"{positions[p][1]} {lv_text}".strip(), p, i, j))
    return out


CHAR_PX, PX_NM = 7.5, 5.0


def place(stacks, fir, lines):
    boxes = []
    app = unary_union([s["spot"] for s in stacks if s["kind"] == "app"])
    for st in sorted(stacks, key=lambda s: (-s["tier"], s["spot"].area)):
        n = len(st["layers"])
        w, h = 15 * CHAR_PX / PX_NM * NM, (n * PITCH) / PX_NM * NM
        st["at"] = []
        spot = st["spot"]
        shapely.prepare(spot)
        x0, y0, x1, y1 = spot.bounds
        step = 1.5 * NM
        cand = [(x0 + a * step, y0 + b * step) for a in range(int((x1 - x0) / step) + 2)
                for b in range(int((y1 - y0) / step) + 2)]
        cand = [c for c in cand if spot.contains(Point(c))]
        # beside APP labels the stacks move away from the boundary
        busy = st["kind"] != "app" and spot.intersection(app).area > 0.25 * spot.area
        want = 9 if st["kind"] == "app" else 32 if busy else 20
        for _ in range(st["n"]):
            best = None
            for cx, cy in cand:
                box = shapely.box(cx - w / 2, cy - h / 2, cx + w / 2, cy + h / 2)
                clash = sum(box.intersection(b).area for b in boxes) / box.area
                out = 1 - box.intersection(spot).area / box.area
                d = Point(cx, cy).distance(fir) / NM
                edge = box.intersection(fir).area / box.area
                same = min((Point(cx, cy).distance(Point(q)) / NM for q in st["at"]), default=None)
                cost = 150 * clash + 90 * out + 40 * edge + 0.5 * abs(d - want)
                cost += 0.7 * box.intersection(lines).length / NM
                cost += max(0, 90 - same) * 0.3 if same is not None else 0
                cost += 0.12 * Point(cx, cy).distance(st["mid"]) / NM if st["n"] == 1 else 0
                if best is None or cost < best[0]:
                    best = (cost, cx, cy, box, clash)
            if best:
                st["at"].append((best[1], best[2]))
                boxes.append(best[3])


def render(draw, stacks, positions, note):
    out = [f"MAP:{MAP_NAME}", f"FOLDER:{FOLDER}", "LAYER:4",
           "//Generated by tools/neighbour-maps/build_neighbour_maps.py - edit the script, not this map",
           f"//{note}", "//BOUNDARIES"]
    n_line = n_text = 0
    filters = set()
    for layer in ("APP", "ACC", "ACC2", "UAC"):
        for style, name in (("solid", "Solid"), ("dash", "Dash")):
            keys = sorted(k for k in draw if k[0] == layer and k[1] == style)
            if not keys:
                continue
            out += [f"COLOR:{COLORS[layer][0]}", f"STYLE:{name}" + (":2" if layer == "UAC" and style == "solid" else "")]
            for k in keys:
                out.append(k[2])
                filters.add(k[2])
                for g in sorted(draw[k], key=lambda g: (-g.coords[0][1], g.coords[0][0])):
                    pts = [fmt(x, y) for x, y in g.coords]
                    for a, b in zip(pts, pts[1:]):
                        if a != b:
                            out.append(f"LINE:{a}:{b}")
                            n_line += 1
    out += ["FILTER_ID_OFF", "//OWNERS", "TEXTALIGN:CC", "FONTSIZE:0"]
    groups = defaultdict(list)
    for st in stacks:
        n = len(st["layers"])
        for colour, f, slot, name, text, *_ in entries(st, positions):
            y = round((slot - (n - 1) / 2) * PITCH)
            for cx, cy in st["at"]:
                at = fmt(cx, cy)
                groups[(colour, f)] += [f"TEXT:{at}:{name}:0:{y - HALF}", f"TEXT:{at}:{text}:0:{y + HALF}"]
    last = None
    for (colour, f), rows in sorted(groups.items()):
        if colour != last:
            out.append(f"COLOR:{COLORS[colour][0]}")
            last = colour
        out += [f] + rows
        filters.add(f)
        n_text += len(rows)
    out.append("FILTER_ID_OFF")
    return "\n".join(out), (n_line, n_text, len(filters))


def patch(path, block):
    text = open(path, encoding="latin-1", newline="").read()
    m = re.search(r"^MAP:" + re.escape(MAP_NAME) + r"\n.*?(?=^MAP:|\Z)", text, re.S | re.M)
    if not m:
        sys.exit(f"MAP:{MAP_NAME} not found in {path}")
    text = text[:m.start()] + block + "\n\n" + text[m.end():]
    for name, (r, g, b) in reversed(list(COLORS.values())):
        line = f"COLORDEF:{name}:{r}:{g}:{b}"
        if re.search(rf"^COLORDEF:{name}:", text, re.M):
            text = re.sub(rf"^COLORDEF:{name}:.*$", line, text, flags=re.M)
        else:
            text = re.sub(rf"^({re.escape(COLORDEF_AFTER)}:.*)$", lambda q: q.group(1) + "\n" + line, text, count=1, flags=re.M)
            if line not in text:
                sys.exit(f"{COLORDEF_AFTER} not found in {path}")
    open(path, "w", encoding="latin-1", newline="").write(text)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ese")
    ap.add_argument("--maps", help="TopSkyMaps.txt to update in place")
    ap.add_argument("--out", help="write the map to this file")
    ap.add_argument("--note", default="", help="comment line, e.g. the ESE version")
    a = ap.parse_args()
    sectors, positions = load(a.ese)
    fir, touching, skipped = prepare(sectors, positions)
    draw, _ = build_lines(fir, touching)
    stacks = build_stacks(fir, touching, draw)
    block, (nl, nt, nf) = render(draw, stacks, positions, a.note or re.sub(r".*/", "", a.ese))
    if a.out:
        open(a.out, "w", encoding="latin-1", newline="\n").write(block + "\n")
    if a.maps:
        patch(a.maps, block)
    print(f"LINE {nl}  TEXT {nt}  FILTER_ID {nf}  label stacks {sum(len(s['at']) for s in stacks)}")
    for s in stacks:
        print(" ", s["kind"], " / ".join(f"{l['unit']} {l['lo']}-{l['hi']}" for l in reversed(s["layers"])), len(s["at"]))


if __name__ == "__main__":
    main()
