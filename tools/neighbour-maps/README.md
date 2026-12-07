# ACC NEIGHBOURS map for TopSky (RADAR)

`build_neighbour_maps.py` generates the map `ACC SECTORS \ ACC NEIGHBOURS` in
`EPWW/Plugins/TopSky/RADAR/TopSkyMaps.txt` from the EPWW ESE. The map is off by
default; while it is on, its content follows the controllers online
(`FILTER_ID`): a sector belongs to the first online position of its ESE OWNER
list.

- Boundaries between two neighbour sectors that both touch the EPWW FIR, out to
  40 NM (upper airspace 50 NM), only while their owners differ. Colour = layer:
  `NBR_APP` yellow, `NBR_ACC` turquoise, `NBR_ACC2` pink (Muenchen ACC),
  `NBR_UAC` blue, 2 px. Dashed = the same sector with other level limits.
- One label stack per stretch of the FIR boundary, one entry per owner with its
  adjoining levels merged: `HVL2 (UY)` / `126.785 365+`. The lowest and highest
  limits are left out (`-285`, `285-365`, `365+`).
- APP sectors are drawn and labelled while an APP position owns them; FIS,
  technical and FL660+ sectors are left out.

```bash
python3 -m venv venv && venv/bin/pip install shapely pyproj
venv/bin/python tools/neighbour-maps/build_neighbour_maps.py EPWW-Sector.ese \
    --maps EPWW/Plugins/TopSky/RADAR/TopSkyMaps.txt --note "EPWW ESE 261001-0001"
```

Only `MAP:ACC NEIGHBOURS` and the `NBR_*` colours are written. Run it again when
neighbour sectors, owners or frequencies change in the ESE.
