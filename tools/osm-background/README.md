# OSM background maps for TopSky (RADAR)

`build_osm_maps.py` generates the `BACKGROUND` folder maps in
`EPWW/Plugins/TopSky/RADAR/TopSkyMaps.txt` from OpenStreetMap data:

| Map | OSM selection |
| --- | --- |
| GEO CITY BOUNDARIES | administrative boundary (`boundary=administrative`, `admin_level` 6-8, named like the town) of every `place=city/town` with `population` >= 50 000; neighbouring towns merged into one outline (GOP, Trójmiasto) |
| GEO RIVERS | `waterway=river` of the main rivers only: Wisła, Odra, Warta, Narew, Bug, San, Noteć, Pilica, Wieprz, Bóbr, Nysa Łużycka (branches such as Martwa Wisła are left out) |
| GEO RAILWAYS | `railway=rail` + `usage=main`, without `service=*` (no sidings, yards, spurs) |
| GEO NATIONAL ROADS (DK) | `highway=trunk/primary` with a 1-2 digit `ref` (drogi krajowe) |
| GEO MOTORWAYS + EXPRESSWAYS | `highway=motorway` and roads with `ref` A*/S* |

All maps are off by default and use the muted `GEO_*` colours defined in the
generated block.

## Generalization

Done in EPSG:2180 (metres), parameters in `PARAMS` at the top of the script:

- ways merged into continuous lines (`linemerge`);
- parallel geometry collapsed into one line: dual carriageways (100 m, DK
  150 m so DK sections running along A/S roads disappear), double-track
  railways (100 m), river side arms (300 m);
- Douglas-Peucker simplification: rivers 500 m, motorways/expressways 600 m,
  railways 600 m, national roads 1000 m;
- short leftovers dropped (5-8 km unless they connect to other lines at both
  ends, anything under 300 m always), everything clipped to the Polish
  border plus 2 km;
- city boundaries: holes removed, neighbouring towns merged, outlines
  simplified with a 300 m tolerance.

## Running

```bash
python3 -m venv venv && venv/bin/pip install osmium shapely pyproj
curl -LO https://download.geofabrik.de/europe/poland-latest.osm.pbf
venv/bin/python tools/osm-background/build_osm_maps.py poland-latest.osm.pbf \
    --maps EPWW/Plugins/TopSky/RADAR/TopSkyMaps.txt --cache osm.pickle
```

The generated block between `//OSM BACKGROUND\\` and `//END OSM BACKGROUND\\`
is replaced in place; nothing else in the file is touched. `--cache` stores
the filtered OSM data so parameter changes re-run in seconds instead of
re-reading the 2 GB extract.

## Licence

Map data © OpenStreetMap contributors, available under the
[Open Database License](https://www.openstreetmap.org/copyright).
