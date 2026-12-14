"""
Prepare the Lyford Mapped Tree Plot (HF032) data for the web map.

Input : data/hf032-01-tree.csv
        data/hf358-01-lyford-tree.csv   (PalEON plots, used to georeference the plot)
Output: data/georef.json        rotation + anchor point from the georeferencing fit, plus the
                                checks that document how well the fit worked
        data/trees.geojson      one point per tree, DBH + condition for every census
        data/basal_area.json    live basal area by species per census year
        data/trees.js, data/basal_area.js   JS copies so the page works from disk

Source of HF032-01 and metadata: https://harvardforest1.fas.harvard.edu/exist/apps/datasets/showData.html?id=HF032
Source of HF358-01 and metadata: https://harvardforest1.fas.harvard.edu/exist/apps/datasets/showData.html?id=HF358

Georeferencing: HF358 has three 20 m radius plots (LF1-LF3) inside the Lyford plot. Each has a
GPS center, and its trees are mapped by distance and azimuth from that center. Each tree's 'tag'
is its HF032 treeid, so every matched tree has a position in the plot grid (xsite, ysite) AND a
position relative to a GPS-located center. Fitting the two gives the rotation of the plot grid
and the position of each GPS center in plot coordinates (the anchor point).

Declination: the HF358 azimuths appear to be magnetic bearings. In logdirection.py, the
base-to-top bearings of 14 fallen logs mapped in HF358 were compared with the true-north log
angles recorded in HF032: the differences centered on about +14 deg (12 of 14 positive), which
matches the NOAA declination at the site. The declination is therefore removed from the HF358
azimuths before the fit. The GPS triangle check below cannot decide this on its own.
"""
import json, math
import numpy as np
import pandas as pd

CSV_IN = "data/hf032-01-tree.csv"
CSV_358 = "data/hf358-01-lyford-tree.csv"
FT_TO_M = 0.3048 #for conversion

YEARS = [1969, 1975, 1991, 2001, 2011, 2021]
SUFFIX = {1969: "69", 1975: "75", 1991: "91", 2001: "01", 2011: "11", 2021: "21"}
PLOT_AREA_HA = 2.88
TOP_N = 8   # species kept separate in the basal-area chart; rest is categorized as OTHER

# GPS centers of the three PalEON plots (HF358 metadata)
CENTERS = {
    "LF1": (42.53065, -72.18346),
    "LF2": (42.53128, -72.18271),
    "LF3": (42.53008, -72.18246),
}

# NOAA declination for 42.53 N, 72.18 W on 2013-05-06 (DGRF2010): 14.47 deg W.
NOAA_DECLINATION_W_DEG = 14.47
# Removed from the HF358 azimuths before fitting (supported by the fallen-log test, see the
# docstring). Set to 0 to treat the azimuths as true north.
DECLINATION_W_DEG = NOAA_DECLINATION_W_DEG
##################################################################################


def deg_lengths(lat):
    """Meters per degree of (latitude, longitude) at a given latitude, WGS84."""
    a  = 6378137.0                # WGS84 semi-major axis (m)
    e2 = 0.00669437999014         # WGS84 first eccentricity squared
    phi = math.radians(lat)
    w = math.sqrt(1 - e2 * math.sin(phi) ** 2)
    return (math.radians(1) * a * (1 - e2) / w ** 3,
            math.radians(1) * a * math.cos(phi) / w)


def wrap180(deg):
    return (deg + 180) % 360 - 180


def fit_georef(t032):
    """Match HF358 trees to HF032 and fit the grid rotation and the plot centers.
    Returns a dict of georeferencing values and a 'checks' dict documenting the fit."""
    t358 = pd.read_csv(CSV_358, encoding="cp1252")
    for col in ["site", "status", "species"]:
        t358[col] = t358[col].astype(str).str.strip()
    for col in ["tag", "distance", "azimuth"]:
        t358[col] = pd.to_numeric(t358[col], errors="coerce")

    counts = {"hf358_live_trees": int((t358["status"] == "Li").sum())}

    # live trees that have a census tag and a mapped position
    t358 = t358[(t358["status"] == "Li") & t358[["tag", "distance", "azimuth"]].notna().all(axis=1)]
    counts["with_tag_and_position"] = len(t358)
    # a tag that appears more than once is ambiguous, so drop those rows
    t358 = t358[~t358["tag"].duplicated(keep=False)]
    counts["after_duplicate_tags_dropped"] = len(t358)

    m = t358.merge(t032[["treeid", "species", "xsite", "ysite"]],
                   left_on="tag", right_on="treeid", suffixes=("_358", "_032"))
    counts["found_in_hf032"] = len(m)

    # red oak and black oak were merged in HF358, so let those two match each other
    OAKS = {"QURU", "QUVE"}
    same = np.array([(a == b) or (a in OAKS and b in OAKS)
                     for a, b in zip(m["species_358"], m["species_032"])])
    m = m[same]
    counts["after_species_check"] = len(m)

    # Position in the plot grid (meters), as a complex number: x + i*y
    sites = m["site"].to_numpy()
    P = (m["xsite"] * FT_TO_M).to_numpy() + 1j * (m["ysite"] * FT_TO_M).to_numpy()

    # Position relative to the GPS center (meters): east + i*north.
    # Subtracting the declination converts magnetic azimuths to true azimuths.
    az = np.radians(m["azimuth"].to_numpy() - DECLINATION_W_DEG)
    V = m["distance"].to_numpy() * (np.sin(az) + 1j * np.cos(az))

    # Model: P = center_in_grid + exp(i*theta) * V   (theta is shared by all three plots)
    def fit(keep):
        num = 0j
        for s in CENTERS:
            k = keep & (sites == s)
            if k.sum() >= 3:
                num += np.sum((P[k] - P[k].mean()) * np.conj(V[k] - V[k].mean()))
        theta = np.angle(num)
        rot = np.exp(1j * theta)

        c = {}
        for s in CENTERS:
            k = keep & (sites == s)
            if k.sum() >= 3:
                c[s] = np.mean(P[k] - rot * V[k])

        res = np.array([abs(P[i] - rot * V[i] - c[sites[i]]) if sites[i] in c else np.inf
                        for i in range(len(P))])
        return theta, c, res

    # some tags were matched by hand in the field and may be wrong, so drop outliers and refit
    keep = np.ones(len(P), bool)
    for _ in range(6):
        theta, c, res = fit(keep)
        keep = res < max(3 * np.median(res[keep]), 1.0)
    theta, c, res = fit(keep)

    if len(c) < 3:
        raise SystemExit(f"Only {len(c)} plot(s) had enough matched trees; cannot georeference.")
    counts["used_in_fit"] = int(keep.sum())

    # check 1: each plot fitted separately should give a similar rotation; scale should be ~1
    per_plot, num_all, den_all = {}, 0j, 0.0
    for s in CENTERS:
        k = keep & (sites == s)
        dP, dV = P[k] - P[k].mean(), V[k] - V[k].mean()
        n_s = np.sum(dP * np.conj(dV))
        num_all += n_s
        den_all += np.sum(np.abs(dV) ** 2)
        per_plot[s] = {"matched": int((sites == s).sum()), "kept": int(k.sum()),
                       "rotation_deg": round(math.degrees(np.angle(n_s)), 2)}
    scale = float(abs(num_all) / den_all)          # about 1.00 if the ft to m conversion is right

    # check 2: GPS triangle. The three GPS centers give the grid's rotation without using
    # any azimuths, so comparing it with the tree-fit rotation tests the compass. With no
    # declination removed, true-north azimuths would give a difference near 0 and magnetic ones
    # near the declination; GPS error (several m over ~100 m sides) is too large to separate
    # the two here, which is why the fallen-log test (logdirection.py) was used instead.
    used = list(c)
    anchor_local = np.mean([c[s] for s in used])
    anchor_lat = np.mean([CENTERS[s][0] for s in used])
    anchor_lon = np.mean([CENTERS[s][1] for s in used])
    m_lat, m_lon = deg_lengths(anchor_lat)

    grid = np.array([c[s] for s in used])
    gps = np.array([complex((CENTERS[s][1] - anchor_lon) * m_lon,
                            (CENTERS[s][0] - anchor_lat) * m_lat) for s in used])
    grid, gps = grid - grid.mean(), gps - gps.mean()
    alpha = np.angle(np.sum(gps * np.conj(grid)))          # best rotation grid -> ENU
    theta_gps = -alpha                                      # same convention as theta
    diff_raw = wrap180(math.degrees(theta - theta_gps) + DECLINATION_W_DEG)   # as if nothing were removed
    resid = np.abs(gps - np.exp(1j * alpha) * grid)
    mean_side = np.mean([abs(gps[a] - gps[b]) for a, b in [(0, 1), (0, 2), (1, 2)]])
    gps_unc = math.degrees(np.sqrt(np.mean(resid ** 2)) / mean_side)

    checks = {
        "counts": counts,
        "per_plot": per_plot,
        "scale": round(scale, 3),
        "rms_residual_m": round(float(np.sqrt(np.mean(res[keep] ** 2))), 2),
        "gps_triangle": {
            "rotation_deg": round(math.degrees(theta_gps), 2),
            "tree_minus_gps_deg_no_declination": round(diff_raw, 2),
            "uncertainty_deg": round(gps_unc, 1),
            "distinguishes_true_from_magnetic": bool(
                abs(abs(diff_raw) - abs(diff_raw - NOAA_DECLINATION_W_DEG)) >= 2 * max(gps_unc, 1.0)),
        },
    }

    return {
        "rotation_deg": math.degrees(theta),
        "anchor_x_m": float(anchor_local.real),                # anchor in plot-grid meters
        "anchor_y_m": float(anchor_local.imag),
        "anchor_lat": float(anchor_lat),
        "anchor_lon": float(anchor_lon),
        "declination_w_deg_removed": DECLINATION_W_DEG,
        "declination_source": "NOAA DGRF2010, 2013-05-06; supported by fallen-log bearing test",
        "checks": checks,
    }


def print_report(g):
    ck, n = g["checks"], g["checks"]["counts"]
    print("georeferencing")
    print(f"  trees: {n['hf358_live_trees']} live in HF358 -> {n['with_tag_and_position']} with tag+position"
          f" -> {n['after_duplicate_tags_dropped']} unique tags -> {n['found_in_hf032']} found in HF032"
          f" -> {n['after_species_check']} species agree -> {n['used_in_fit']} used (outliers trimmed)")
    for s, p in ck["per_plot"].items():
        print(f"  {s}: {p['kept']} of {p['matched']} kept, rotation {p['rotation_deg']:.1f} deg")
    print(f"  pooled rotation {g['rotation_deg']:.2f} deg | scale {ck['scale']:.3f} (about 1.00 expected)"
          f" | rms residual {ck['rms_residual_m']:.2f} m")
    gp = ck["gps_triangle"]
    print(f"  GPS triangle rotation {gp['rotation_deg']:.1f} deg; tree fit minus GPS with no declination removed: "
          f"{gp['tree_minus_gps_deg_no_declination']:+.1f} deg (+/- {gp['uncertainty_deg']:.1f})"
          f"{'' if gp['distinguishes_true_from_magnetic'] else ' -> cannot separate true from magnetic'}")
    print(f"  declination removed from HF358 azimuths: {g['declination_w_deg_removed']:g} deg W")
    print(f"  anchor {g['anchor_lat']:.6f}, {g['anchor_lon']:.6f}")


##################################################################################
df = pd.read_csv(CSV_IN, encoding="cp1252")

#clean text columns (trailing spaces, 'NA' strings)
df["species"] = df["species"].str.strip()
for y, s in SUFFIX.items():
    df[f"dbh{s}"] = pd.to_numeric(df[f"dbh{s}"], errors="coerce")
    df[f"cond{s}"] = df[f"cond{s}"].astype("string").str.strip()

# georeference the plot using the PalEON plots (see docstring)
georef = fit_georef(df)
with open("data/georef.json", "w") as f:
    json.dump(georef, f, indent=1)
print_report(georef)

CENTER_LAT, CENTER_LON = georef["anchor_lat"], georef["anchor_lon"]
ROTATION_DEG = georef["rotation_deg"]
cx, cy = georef["anchor_x_m"], georef["anchor_y_m"]

# feet to meters, then local meters to WGS84
df["x_m"] = df["xsite"] * FT_TO_M
df["y_m"] = df["ysite"] * FT_TO_M
th = math.radians(ROTATION_DEG)
dx, dy = df["x_m"] - cx, df["y_m"] - cy                 # offset from anchor (m)
east  = dx * math.cos(th) + dy * math.sin(th)           # clockwise rotation
north = -dx * math.sin(th) + dy * math.cos(th)

# length of one degree at the anchor, from the WGS84 ellipsoid
m_per_deg_lat, m_per_deg_lon = deg_lengths(CENTER_LAT)

df["lat"] = CENTER_LAT + north / m_per_deg_lat
df["lon"] = CENTER_LON + east / m_per_deg_lon

# live DBH per census: a tree counts as alive only if cond == 'L' and DBH exists 
for y, s in SUFFIX.items():
    alive = (df[f"cond{s}"] == "L") & df[f"dbh{s}"].notna()
    df[f"live{s}"] = alive
    df[f"ba{s}"] = (math.pi * (df[f"dbh{s}"] / 2) ** 2 / 10_000).where(alive)  # m^2

# GeoJSON (one feature per tree; arrays are ordered like YEARS) 
def num(v):
    return None if pd.isna(v) else round(float(v), 2)

features = []
for r in df.itertuples(index=False):
    r = r._asdict() if hasattr(r, "_asdict") else r
    live = [bool(r[f"live{s}"]) for s in SUFFIX.values()]
    if not any(live):
        continue                      # never alive in a census so nothing to draw
    features.append({
        "type": "Feature",
        "geometry": {"type": "Point", "coordinates": [round(r["lon"], 7), round(r["lat"], 7)]},
        "properties": {
            "id": int(r["treeid"]),
            "species": r["species"],
            "block": r["block"],
            "dbh": [num(r[f"dbh{s}"]) if lv else None for s, lv in zip(SUFFIX.values(), live)],
            "meas1991": None if pd.isna(r["meas3yr"]) else int(r["meas3yr"]),
        },
    })
with open("data/trees.geojson", "w") as f:
    json.dump({"type": "FeatureCollection", "features": features}, f, separators=(",", ":"))

# basal area by species and year (m^2 and m^2/ha) 
long = pd.concat(
    [df[["species", f"ba{s}", f"live{s}"]].rename(columns={f"ba{s}": "ba", f"live{s}": "live"}).assign(year=y)
     for y, s in SUFFIX.items()]
)
long = long[long["live"]]
totals = long.groupby("species")["ba"].sum().sort_values(ascending=False)
top = list(totals.index[:TOP_N])
long["group"] = long["species"].where(long["species"].isin(top), "OTHER")
ba = long.groupby(["year", "group"])["ba"].sum().unstack(fill_value=0).reindex(YEARS, fill_value=0)
cnt = long.groupby(["year", "group"]).size().unstack(fill_value=0).reindex(YEARS, fill_value=0)

groups = top + (["OTHER"] if "OTHER" in ba.columns else [])
out = {
    "years": YEARS,
    "species": groups,
    "plot_area_ha": PLOT_AREA_HA,
    "rows": [
        {"year": y, **{g: round(float(ba.loc[y, g]) / PLOT_AREA_HA, 3) for g in groups}}  # m^2/ha
        for y in YEARS
    ],
    "counts": [{"year": y, **{g: int(cnt.loc[y, g]) for g in groups}} for y in YEARS],
}
with open("data/basal_area.json", "w") as f:
    json.dump(out, f, indent=1)

# JS copies of the data so the page also works when opened straight from disk
with open("data/trees.geojson") as src, open("data/trees.js", "w") as f:
    f.write("const trees_data = " + src.read() + ";")
with open("data/basal_area.json") as src, open("data/basal_area.js", "w") as f:
    f.write("const ba_raw = " + src.read() + ";")

print(f"trees in CSV: {len(df)} | trees written to GeoJSON: {len(features)}")

####################################################################
################# Print outs #######################################
# georeferencing
#   trees: 135 live in HF358 -> 135 with tag+position -> 129 unique tags -> 129 found in HF032 -> 126 species agree -> 123 used (outliers trimmed)
#   LF1: 38 of 38 kept, rotation -3.8 deg
#   LF2: 37 of 40 kept, rotation -5.9 deg
#   LF3: 48 of 48 kept, rotation -3.7 deg
#   pooled rotation -4.35 deg | scale 1.000 (about 1.00 expected) | rms residual 1.56 m
#   GPS triangle rotation 2.9 deg; tree fit minus GPS with no declination removed: +7.2 deg (+/- 3.1) -> cannot separate true from magnetic
#   declination removed from HF358 azimuths: 14.47 deg W
#   anchor 42.530670, -72.182877
# trees in CSV: 6315 | trees written to GeoJSON: 5117
##########################################################################################################