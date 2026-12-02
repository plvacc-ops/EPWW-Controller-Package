#!/usr/bin/env python3
"""
Build generalized OpenStreetMap background maps (rivers, roads, railways,
city boundaries) for EPWW/Plugins/TopSky/RADAR/TopSkyMaps.txt.

Data: (c) OpenStreetMap contributors, ODbL 1.0 - https://www.openstreetmap.org/copyright

Usage:
    pip install osmium shapely pyproj
    curl -LO https://download.geofabrik.de/europe/poland-latest.osm.pbf
    python build_osm_maps.py poland-latest.osm.pbf \
        --maps ../../EPWW/Plugins/TopSky/RADAR/TopSkyMaps.txt

The generated block sits between the "//OSM BACKGROUND\\" and
"//END OSM BACKGROUND\\" lines of TopSkyMaps.txt and is replaced on every
run. If the block does not exist yet it is inserted before the first map
section ("//EPWW-MISC\\"), so the background is drawn below all other maps.
All geometry work is done in EPSG:2180 (metres); see PARAMS for the
generalization settings.
"""

import argparse
import os
import pickle
import re
import sys
import time
from collections import defaultdict

import osmium
import pyproj
import shapely
from shapely.geometry import LineString, MultiLineString, Point
from shapely.ops import unary_union

# --------------------------------------------------------------------------
# Generalization parameters (all distances in metres, areas in m^2)
# --------------------------------------------------------------------------
PARAMS = {
    # Everything is clipped to the Polish land border plus this margin
    # (keeps border rivers such as Odra / Nysa Luzycka / Bug).
    "clip_margin": 2000,
    "rivers": {
        # main rivers only, matched exactly on name:pl / name (or one of the
        # "A / B" parts of a bilingual border-river name)
        "names": ("Wisła", "Odra", "Warta", "Narew", "Bug", "San", "Noteć",
                  "Pilica", "Wieprz", "Bóbr", "Nysa Łużycka"),
        "min_river_length": 20_000,   # drops unrelated small rivers sharing a name
        "dedupe": 300,                # collapse parallel arms / side channels
        "simplify": 500,
        "min_part": 5000,
    },
    "motorways": {
        "dedupe": 100,                # merge the two carriageways into one line
        "simplify": 600,
        "min_part": 5000,
    },
    "national_roads": {
        "dedupe": 150,                # also swallows DK running along A/S roads
        "simplify": 1000,
        "min_part": 8000,
    },
    "railways": {
        "usage": ("main",),           # OSM usage=* values kept
        "dedupe": 100,                # merge parallel tracks into one line
        "simplify": 600,
        "min_part": 8000,
    },
    "cities": {
        "min_population": 50_000,     # place=city/town with population >= this
        # administrative boundary: smallest admin_level 6-8 area carrying the
        # town's name around its place node; neighbouring towns are merged
        # into one outline (GOP, Trojmiasto)
        "city_levels": ("6", "7", "8"),
        "simplify": 300,
        "min_area": 1_000_000,        # drop enclaves / slivers after merging
    },
}

# Pieces shorter than this are never drawn (invisible at radar scale).
MIN_SCRAP = 300

COLORS = [
    # Muted, close to the RADAR background (100,100,100) so they stay subtle.
    ("GEO_RIVER", (78, 96, 120)),
    ("GEO_MOTORWAY", (128, 112, 86)),
    ("GEO_ROAD", (120, 112, 98)),
    ("GEO_RAIL", (76, 76, 76)),
    ("GEO_CITY", (86, 86, 86)),
]

# (map name, colour, style, key in the generated geometry dict)
MAPS = [
    ("GEO CITY BOUNDARIES", "GEO_CITY", "SOLID", "cities"),
    ("GEO RIVERS", "GEO_RIVER", "SOLID", "rivers"),
    ("GEO RAILWAYS", "GEO_RAIL", "SOLID", "railways"),
    ("GEO NATIONAL ROADS (DK)", "GEO_ROAD", "SOLID", "national_roads"),
    ("GEO MOTORWAYS + EXPRESSWAYS", "GEO_MOTORWAY", "SOLID", "motorways"),
]
FOLDER = "BACKGROUND"
BEGIN_MARK = "//OSM BACKGROUND\\\\"
END_MARK = "//END OSM BACKGROUND\\\\"
INSERT_BEFORE = "//EPWW-MISC\\\\"

RE_AS = re.compile(r"^[AS]\s?\d+[A-Z]?$")
RE_DK = re.compile(r"^\d{1,2}$")

TO_M = pyproj.Transformer.from_crs("EPSG:4326", "EPSG:2180", always_xy=True)
TO_LL = pyproj.Transformer.from_crs("EPSG:2180", "EPSG:4326", always_xy=True)


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", file=sys.stderr, flush=True)


def project(geom, tf):
    return shapely.transform(geom, lambda xy: _tf_xy(tf, xy))


def _tf_xy(tf, xy):
    x, y = tf.transform(xy[:, 0], xy[:, 1])
    out = xy.copy()
    out[:, 0] = x
    out[:, 1] = y
    return out


# --------------------------------------------------------------------------
# 1. Read OSM
# --------------------------------------------------------------------------
def read_osm(pbf):
    wkb = osmium.geom.WKBFactory()
    data = {
        "rivers": defaultdict(list),   # name -> [LineString]
        "motorways": [],
        "national_roads": [],
        "railways": [],
        "places": [],                  # (name, population, Point)
        "cities": [],                  # (name, admin_level, MultiPolygon)
        "border": None,
    }
    keep = osmium.filter.TagFilter(
        ("waterway", "river"),
        ("highway", "motorway"), ("highway", "trunk"), ("highway", "primary"),
        ("railway", "rail"),
        ("place", "city"), ("place", "town"),
        ("admin_level", "2"),
        *[("admin_level", v) for v in PARAMS["cities"]["city_levels"]],
    )
    area_filter = osmium.filter.TagFilter(
        ("admin_level", "2"),
        *[("admin_level", v) for v in PARAMS["cities"]["city_levels"]],
    )
    fp = (osmium.FileProcessor(pbf)
          .with_locations()
          .with_areas(area_filter)
          .with_filter(keep))

    rail_usage = set(PARAMS["railways"]["usage"])
    n = 0
    for o in fp:
        n += 1
        if n % 500_000 == 0:
            log(f"  {n} objects")
        t = o.tags
        if o.is_node():
            if t.get("place") in ("city", "town"):
                pop = _int(t.get("population"))
                data["places"].append((t.get("name", "?"), pop,
                                       Point(o.location.lon, o.location.lat)))
            continue
        if o.is_area():
            try:
                geom = shapely.from_wkb(wkb.create_multipolygon(o))
            except Exception:
                continue
            level = t.get("admin_level")
            if level == "2" and t.get("ISO3166-1") == "PL":
                data["border"] = geom
            elif (level in PARAMS["cities"]["city_levels"] and
                  t.get("boundary") == "administrative" and "name" in t):
                data["cities"].append((t.get("name"), level, geom))
            continue
        if not o.is_way():
            continue

        def line():
            try:
                return shapely.from_wkb(wkb.create_linestring(o))
            except Exception:
                return None

        if t.get("waterway") == "river":
            name = river_name(t)
            if name and t.get("tunnel") != "culvert":
                g = line()
                if g is not None:
                    data["rivers"][name].append(g)
        elif t.get("railway") == "rail":
            if ("service" not in t and t.get("usage") in rail_usage):
                g = line()
                if g is not None:
                    data["railways"].append(g)
        elif t.get("highway") in ("motorway", "trunk", "primary"):
            refs = [r.strip() for r in t.get("ref", "").split(";") if r.strip()]
            hw = t.get("highway")
            if hw == "motorway" or any(RE_AS.match(r) for r in refs):
                g = line()
                if g is not None:
                    data["motorways"].append(g)
            elif any(RE_DK.match(r) for r in refs):
                g = line()
                if g is not None:
                    data["national_roads"].append(g)
    log(f"  read {n} filtered objects")
    if data["border"] is None:
        # regional test extracts do not contain the complete national border
        log("WARNING: Polish border not found, clipping to the data extent")
        pts = [p for _, _, p in data["places"]] or [Point(19, 52)]
        data["border"] = shapely.MultiPoint(pts).envelope.buffer(0.5)
    return data


RIVER_NAMES = set(PARAMS["rivers"]["names"])


def river_name(t):
    for key in ("name:pl", "name"):
        for part in re.split(r"\s*[/;]\s*", t.get(key, "")):
            if part in RIVER_NAMES:
                return part
    return None


def _int(s):
    if not s:
        return 0
    s = re.sub(r"[\s.,]", "", s)
    return int(s) if s.isdigit() else 0


# --------------------------------------------------------------------------
# 2. Generalize
# --------------------------------------------------------------------------
def explode(g):
    if g is None or g.is_empty:
        return []
    if isinstance(g, LineString):
        return [g]
    if hasattr(g, "geoms"):
        out = []
        for p in g.geoms:
            out.extend(explode(p))
        return out
    return []


def merge(lines):
    """Join ways that share end nodes into the longest possible lines."""
    lines = [l for g in lines for l in explode(g) if len(l.coords) >= 2]
    if not lines:
        return []
    return explode(shapely.line_merge(MultiLineString(lines)))


def dedupe(lines, dist):
    """Collapse parallel lines (dual carriageways, double track) into one.

    Lines are processed longest first; every later line loses the parts that
    run within `dist` of a line already kept."""
    if dist <= 0:
        return lines
    lines = sorted(lines, key=lambda l: -l.length)
    buffers = shapely.buffer(lines, dist, cap_style="flat")
    tree = shapely.STRtree(buffers)
    kept = [None] * len(lines)
    for i, ln in enumerate(lines):
        near = [j for j in tree.query(ln) if j < i and kept[j] is not None]
        if near:
            mask = unary_union([buffers[j] for j in near])
            ln = ln.difference(mask)
        kept[i] = ln if not ln.is_empty else None
    return [k for k in kept if k is not None]


def generalize_lines(lines, p):
    lines = merge(lines)
    lines = dedupe(lines, p.get("dedupe", 0))
    lines = merge(lines)
    lines = [ln.simplify(p["simplify"], preserve_topology=False) for ln in lines]
    lines = [ln for ln in lines if len(ln.coords) >= 2 and ln.length > 0]
    # Scraps under MIN_SCRAP (roundabouts, junction slivers) are always
    # dropped; short parts are kept only when they connect to other lines at both ends
    # (pieces between junctions); isolated stubs and slivers are dropped.
    tree = shapely.STRtree(lines)
    out = []
    for i, ln in enumerate(lines):
        if ln.length < MIN_SCRAP:
            continue
        if ln.length < p["min_part"]:
            ends = [Point(ln.coords[0]), Point(ln.coords[-1])]
            linked = all(any(int(j) != i for j in tree.query(e, predicate="dwithin",
                                                            distance=100))
                         for e in ends)
            if not linked:
                continue
        out.append(ln)
    return out


def clip(lines, area):
    shapely.prepare(area)
    out = []
    for ln in lines:
        if area.contains(ln):
            out.append(ln)
        else:
            out.extend(explode(ln.intersection(area)))
    return out


def build_rivers(rivers, area, p):
    out = []
    for name in sorted(rivers):
        parts = clip(merge([project(l, TO_M) for l in rivers[name]]), area)
        if not parts:
            continue
        # one name can belong to several unrelated rivers: group touching parts
        for comp in components(parts, 50):
            if sum(l.length for l in comp) >= p["min_river_length"]:
                out.extend(comp)
    return generalize_lines(out, p)


def components(lines, tol):
    """Group lines whose geometries come within `tol` of each other."""
    bufs = shapely.buffer(lines, tol)
    tree = shapely.STRtree(bufs)
    parent = list(range(len(lines)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, b in enumerate(bufs):
        for j in tree.query(b, predicate="intersects"):
            ri, rj = find(i), find(int(j))
            if ri != rj:
                parent[ri] = rj
    groups = defaultdict(list)
    for i, l in enumerate(lines):
        groups[find(i)].append(l)
    return list(groups.values())


def build_cities(places, cities, area, p):
    """Simplified administrative boundaries of the larger towns."""
    by_name = defaultdict(list)
    for name, level, geom in cities:
        by_name[name].append(geom)
    big = [(n, pop, project(pt, TO_M)) for n, pop, pt in places
           if pop >= p["min_population"]]
    big = [b for b in big if area.contains(b[2])]
    bounds, missing = [], []
    for name, _, pt in big:
        found = [g for g in (project(c, TO_M) for c in by_name.get(name, []))
                 if g.contains(pt)]
        if found:
            bounds.append(min(found, key=lambda g: g.area))
        else:
            missing.append(name)
    if missing:
        log(f"  no administrative boundary for: {', '.join(sorted(missing))}")
    merged = unary_union(bounds)
    polys = [g for g in getattr(merged, "geoms", [merged]) if not g.is_empty]
    log(f"  {len(big)} towns >= {p['min_population']} -> {len(polys)} outlines")
    out = []
    for poly in sorted(polys, key=lambda g: (g.centroid.y, g.centroid.x)):
        s = shapely.Polygon(poly.exterior).simplify(p["simplify"])
        for part in getattr(s, "geoms", [s]):
            if not part.is_empty and part.area >= p["min_area"]:
                out.append(LineString(part.exterior.coords))
    return out, len(big)


# --------------------------------------------------------------------------
# 3. Write TopSky maps
# --------------------------------------------------------------------------
def dms(v, pos, neg):
    h = pos if v >= 0 else neg
    ms = round(abs(v) * 3_600_000)
    d, r = divmod(ms, 3_600_000)
    m, r = divmod(r, 60_000)
    s, f = divmod(r, 1000)
    return f"{h}{d:03d}.{m:02d}.{s:02d}.{f:03d}"


def to_lines(geoms):
    """WGS84 LINE: records, consecutive duplicate points removed."""
    out = []
    for g in geoms:
        ll = project(g, TO_LL)
        pts = [f"{dms(y, 'N', 'S')}:{dms(x, 'E', 'W')}" for x, y in ll.coords]
        dedup = [pts[0]] + [b for a, b in zip(pts, pts[1:]) if a != b]
        for a, b in zip(dedup, dedup[1:]):
            out.append(f"LINE:{a}:{b}")
    return out


def sort_key(g):
    c = g.coords[0]
    return (-round(c[1], -2), round(c[0], -2), -g.length)


def render(geoms, stamp):
    lines = [
        BEGIN_MARK,
        "// Generated by tools/osm-background/build_osm_maps.py - edit the script, not this block",
        "// Data (c) OpenStreetMap contributors, ODbL 1.0, https://www.openstreetmap.org/copyright",
        f"// Source: Geofabrik poland-latest.osm.pbf, OSM data as of {stamp}",
        "",
    ]
    for name, (r, g, b) in COLORS:
        lines.append(f"COLORDEF:{name}:{r}:{g}:{b}")
    stats = []
    for name, color, style, key in MAPS:
        recs = to_lines(sorted(geoms[key], key=sort_key))
        stats.append((name, len(geoms[key]), len(recs)))
        lines += ["", f"MAP:{name}", f"FOLDER:{FOLDER}", f"COLOR:{color}",
                  f"STYLE:{style}"]
        lines += recs
    lines += ["", END_MARK]
    return "\n".join(lines), stats


def patch(path, block):
    with open(path, "r", encoding="latin-1", newline="") as f:
        text = f.read()
    nl = "\r\n" if "\r\n" in text else "\n"
    block = block.replace("\n", nl)
    b, e = text.find(BEGIN_MARK), text.find(END_MARK)
    if b >= 0 and e > b:
        text = text[:b] + block + text[e + len(END_MARK):]
    else:
        i = text.find(INSERT_BEFORE)
        if i < 0:
            sys.exit(f"{INSERT_BEFORE} not found in {path}")
        text = text[:i] + block + nl + nl + text[i:]
    with open(path, "w", encoding="latin-1", newline="") as f:
        f.write(text)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("pbf", help="Geofabrik poland-latest.osm.pbf")
    ap.add_argument("--maps", help="TopSkyMaps.txt to update in place")
    ap.add_argument("--out", help="also write the generated block to this file")
    ap.add_argument("--cache", help="pickle of the filtered OSM data (speeds up re-runs)")
    args = ap.parse_args()

    rd = osmium.io.Reader(args.pbf, osmium.osm.osm_entity_bits.NOTHING)
    stamp = rd.header().get("osmosis_replication_timestamp") or "unknown"
    rd.close()
    d = None
    if args.cache and os.path.exists(args.cache):
        log(f"using cached OSM data {args.cache}")
        with open(args.cache, "rb") as f:
            d = pickle.load(f)
        if "cities" not in d:
            log("cache predates city boundaries, re-reading")
            d = None
    if d is None:
        log(f"reading {args.pbf} ({stamp})")
        d = read_osm(args.pbf)
        d["rivers"] = dict(d["rivers"])
        if args.cache:
            with open(args.cache, "wb") as f:
                pickle.dump(d, f, protocol=pickle.HIGHEST_PROTOCOL)

    border = project(d["border"], TO_M)
    area = border.buffer(PARAMS["clip_margin"])
    geoms = {}
    log("rivers")
    geoms["rivers"] = build_rivers(d["rivers"], area, PARAMS["rivers"])
    for key in ("motorways", "national_roads", "railways"):
        log(key)
        lines = clip(merge([project(l, TO_M) for l in d[key]]), area)
        geoms[key] = generalize_lines(lines, PARAMS[key])
    log("city boundaries")
    geoms["cities"], ntowns = build_cities(d["places"], d["cities"], border,
                                           PARAMS["cities"])

    block, stats = render(geoms, stamp)
    if args.out:
        with open(args.out, "w", encoding="latin-1", newline="\n") as f:
            f.write(block + "\n")
    if args.maps:
        patch(args.maps, block)
    total = 0
    print(f"{'map':32} {'polylines':>9} {'LINE records':>12}")
    for name, n, recs in stats:
        total += recs
        print(f"{name:32} {n:9d} {recs:12d}")
    print(f"{'total':32} {'':9} {total:12d}")
    print(f"towns >= {PARAMS['cities']['min_population']}: {ntowns}")


if __name__ == "__main__":
    main()
