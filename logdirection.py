"""
Test whether the HF358 azimuths are true north or magnetic, using fallen logs.

HF032 (2011, 2021) records each fallen stem's orientation in degrees TRUE north (angle11 / angle21)
and its length in feet. HF358 maps the same logs (status 'Lo') by distance + azimuth from a plot
center, for both the base (distance, azimuth) and the top (dist_top, az_top). The bearing from
base to top computed from HF358 should therefore equal the HF032 angle if the HF358 azimuths
are true north.

Difference = HF358 bearing - HF032 angle
  near 0    -> HF358 azimuths are true north        (DECLINATION_W_DEG = 0)
  near +14  -> HF358 azimuths are magnetic (W decl)  (set DECLINATION_W_DEG to the NOAA value)
  near 180  -> one dataset points from the other end of the log; the script also reports the
               difference with one bearing flipped, so use whichever cluster is tighter

Input : data/hf032-01-tree.csv, data/hf358-01-lyford-tree.csv
Output: printed summary (nothing is written)

Source of HF032-01 and metadata: https://harvardforest1.fas.harvard.edu/exist/apps/datasets/showData.html?id=HF032
Source of HF358-01 and metadata: https://harvardforest1.fas.harvard.edu/exist/apps/datasets/showData.html?id=HF358
"""
import numpy as np
import pandas as pd

CSV_032 = "data/hf032-01-tree.csv"
CSV_358 = "data/hf358-01-lyford-tree.csv"
FT_TO_M = 0.3048

# keep a match only if the HF358 and HF032 log lengths agree within this ratio range
# guards against wrong tags and logs that were re-measured or had broken apart as mentioned in metadata
LEN_RATIO_MIN, LEN_RATIO_MAX = 0.7, 1.4


# helpers 
def wrap180(x):
    """Wrap angles in degrees to -180..180."""
    return (np.asarray(x, dtype=float) + 180.0) % 360.0 - 180.0


def circ_mean(deg):
    """Circular mean of angles in degrees, wrapped to -180..180."""
    a = np.radians(np.asarray(deg, dtype=float))
    return float(np.degrees(np.arctan2(np.sin(a).mean(), np.cos(a).mean())))


def summarize(label, diff):
    """Print the center and spread of a set of angle differences."""
    center = circ_mean(diff)
    dev = wrap180(diff - center)
    print(f"\n{label}")
    print(f"  circular mean: {center:7.1f} deg")
    print(f"  median:        {np.median(wrap180(diff - center)) + center:7.1f} deg")
    print(f"  spread (std):  {np.std(dev):7.1f} deg   | within 15 deg of the mean: "
          f"{(np.abs(dev) <= 15).sum()} of {len(diff)}")
    return center, np.std(dev)


def en(d, az):
    """distance + azimuth (degrees from north) -> east + i*north, as a numpy array."""
    a = np.radians(np.asarray(az, dtype=float))
    return np.asarray(d, dtype=float) * (np.sin(a) + 1j * np.cos(a))


# load 
t032 = pd.read_csv(CSV_032, encoding="cp1252")
t358 = pd.read_csv(CSV_358, encoding="cp1252")

for col in ["treeid", "angle11", "length11", "angle21", "length21"]:
    if col in t032.columns:
        t032[col] = pd.to_numeric(t032[col], errors="coerce")
    else:
        print(f"note: HF032 has no column '{col}'")

t358["status"] = t358["status"].astype(str).str.strip()
t358["site"] = t358["site"].astype(str).str.strip()
for col in ["tag", "distance", "azimuth", "dist_top", "az_top"]:
    t358[col] = pd.to_numeric(t358[col], errors="coerce")


# find logs in HF358 
logs = t358[t358["status"] == "Lo"]
print(f"HF358 rows with status 'Lo' (logs): {len(logs)}")

logs = logs.dropna(subset=["tag", "distance", "azimuth", "dist_top", "az_top"])
print(f"  ...with a tag, a base position and a top position: {len(logs)}")

dup = logs["tag"].duplicated(keep=False)
if dup.any():
    print(f"  ...dropping {dup.sum()} rows with duplicated tags")
    logs = logs[~dup]

# bearing from the base of the log to its top, and the log's length (m)
v = en(logs["dist_top"], logs["az_top"]) - en(logs["distance"], logs["azimuth"])
logs = logs.assign(bearing358=np.degrees(np.arctan2(v.real, v.imag)) % 360,
                   len358=np.abs(v))


# match to HF032 
m = logs.merge(t032[["treeid", "angle11", "length11", "angle21", "length21"]],
               left_on="tag", right_on="treeid")
print(f"  ...with a matching treeid in HF032: {len(m)}")

# use the 2011 measurement, or the 2021 one when 2011 is missing
m["angle032"] = m["angle11"].fillna(m["angle21"])
m["len032"] = m["length11"].fillna(m["length21"]) * FT_TO_M
m = m.dropna(subset=["angle032", "len032"])
print(f"  ...with an angle and length recorded in HF032: {len(m)}")

m = m[m["len032"] > 0]
ratio = m["len358"] / m["len032"]
m = m[ratio.between(LEN_RATIO_MIN, LEN_RATIO_MAX)].copy()
print(f"  ...with lengths agreeing within x{LEN_RATIO_MIN}-{LEN_RATIO_MAX}: {len(m)}")

if len(m) == 0:
    raise SystemExit("\nNo logs left to compare. Try widening LEN_RATIO_MIN/MAX, or check which "
                     "columns HF032 uses for fallen-stem angles.")
if len(m) < 5:
    print("\nwarning: fewer than 5 logs, so treat the result below as weak evidence.")


# compare bearings 
diff_as_is = wrap180(m["bearing358"] - m["angle032"])           # same end of the log
diff_flipped = wrap180(m["bearing358"] - m["angle032"] - 180)   # opposite end of the log

c0, s0 = summarize("HF358 bearing - HF032 angle (as recorded)", diff_as_is)
c1, s1 = summarize("HF358 bearing - HF032 angle (one flipped by 180 deg)", diff_flipped)

# the better-aligned version is the one with the tighter cluster
if s1 < s0:
    center, label = c1, "flipped by 180 deg"
else:
    center, label = c0, "as recorded"
print(f"\ntighter cluster: {label}, centered at {center:+.1f} deg")

if abs(center) < 7:
    print("  -> close to 0: HF358 azimuths look like TRUE north (keep DECLINATION_W_DEG = 0).")
elif abs(center - 14) < 7:
    print("  -> close to +14: HF358 azimuths look MAGNETIC. Set DECLINATION_W_DEG to the NOAA "
          "value for 42.53, -72.18 in May 2013.")
else:
    print("  -> between the two or outside them: not conclusive. Look at the per-log table below.")

# per-log table so can spot outliers or a second cluster
out = pd.DataFrame({
    "site": m["site"], "tag": m["tag"].astype(int),
    "hf358_bearing": m["bearing358"].round(0), "hf032_angle": m["angle032"].round(0),
    "diff": (diff_flipped if s1 < s0 else diff_as_is).round(0),
    "len358_m": m["len358"].round(1), "len032_m": m["len032"].round(1),
}).sort_values("diff")
print("\n" + out.to_string(index=False))

####################################################################
################# Print outs #######################################
# HF358 rows with status 'Lo' (logs): 27
#   ...with a tag, a base position and a top position: 16
#   ...with a matching treeid in HF032: 16
#   ...with an angle and length recorded in HF032: 16
#   ...with lengths agreeing within x0.7-1.4: 14

# HF358 bearing - HF032 angle (as recorded)
#   circular mean:    14.1 deg
#   median:           18.1 deg
#   spread (std):     37.2 deg   | within 15 deg of the mean: 11 of 14

# HF358 bearing - HF032 angle (one flipped by 180 deg)
#   circular mean:  -165.9 deg
#   median:         -161.9 deg
#   spread (std):     37.2 deg   | within 15 deg of the mean: 11 of 14

# tighter cluster: as recorded, centered at +14.1 deg
#   -> close to +14: HF358 azimuths look MAGNETIC. Set DECLINATION_W_DEG to the NOAA value for 42.53, -72.18 in May 2013.

# site  tag  hf358_bearing  hf032_angle  diff  len358_m  len032_m
#  LF2 1833          254.0        281.0 -27.0       7.5       7.2
#  LF3  988          260.0        262.0  -2.0       9.1      10.6
#  LF1 2711          323.0        322.0   1.0       4.3       4.2
#  LF3 1209           68.0         62.0   6.0      15.6      15.2
#  LF1 3871          290.0        282.0   8.0      11.9      14.8
#  LF3 4146          226.0        215.0  11.0      15.6      17.8
#  LF1 3847          134.0        116.0  18.0       9.9      10.7
#  LF3 4793          339.0        321.0  18.0      14.2      15.8
#  LF2 1564          301.0        282.0  19.0      10.7      14.3
#  LF3 4172          165.0        146.0  19.0      14.2      15.0
#  LF3 1082          205.0        184.0  21.0      12.8      12.8
#  LF3 4100          314.0        292.0  22.0      15.8      15.5
#  LF3 4158            4.0        340.0  24.0       9.5      11.2
#  LF1 3926          154.0          8.0 146.0      10.1      10.4
##########################################################################