# Growing-season (DOY 112-302, 2017-2025) site means: series used for calibration versus the nearest ASOS station.
import csv, json, os, datetime, statistics as st
W = os.path.expanduser("~/mnt/Climate_change_20260824/00_Common/weather_data_all_v4.csv")
near = {"Gunwi": 278, "Yeongju": 272, "Jangsu": 248, "Geochang": 284, "Chungju": 127, "Pocheon": 95, "Cheongsong": None, "Hwaseong": None}
elev = {"Gunwi": 81, "Cheongsong": 636, "Yeongju": 135, "Jangsu": 419, "Geochang": 220, "Chungju": 148, "Pocheon": 217, "Hwaseong": 46}
data = json.load(open("daily_cache.json")); obs = {(r["Region"], r["date"]): r for r in csv.DictReader(open(W, encoding="utf-8-sig"))}
def f(x):
    try: return float(x)
    except: return None
keys = ("avg_temp", "max_temp", "min_temp"); U, N = {}, {}
for site, stn in near.items():
    for i, k in enumerate(keys):
        u, n = [], []
        for y in range(2017, 2026):
            for doy in range(112, 303):
                dt = datetime.date(y, 1, 1) + datetime.timedelta(doy - 1); o = obs[(site, dt.isoformat())]
                if stn is None: u.append(f(o[k])); n.append(f(o[k])); continue
                vals = data[f"{stn}-{y}-{dt.month:02d}"]
                x = f(vals[dt.day - 1][i]) if len(vals) >= dt.day else None
                if x is None: continue
                u.append(f(o[k])); n.append(x)
        U[(site, k)] = st.mean(u); N[(site, k)] = st.mean(n)
def corr(a, b):
    ma, mb = st.mean(a), st.mean(b); return sum((x - ma) * (y - mb) for x, y in zip(a, b)) / (sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b)) ** 0.5
e = [elev[s] for s in near]
for k in keys:
    us = [U[(s, k)] for s in near]; ns = [N[(s, k)] for s in near]
    print(k, "used: %.2f to %.2f (range %.2f, sd %.2f) | nearest: %.2f to %.2f (range %.2f, sd %.2f) | r with site elevation: used %.2f, nearest %.2f" % (min(us), max(us), max(us) - min(us), st.stdev(us), min(ns), max(ns), max(ns) - min(ns), st.stdev(ns), corr(us, e), corr(ns, e)))
for s in near: print(s, "Tmean used %.2f nearest %.2f | Tmax used %.2f nearest %.2f | Tmin used %.2f nearest %.2f" % (U[(s, "avg_temp")], N[(s, "avg_temp")], U[(s, "max_temp")], N[(s, "max_temp")], U[(s, "min_temp")], N[(s, "min_temp")]))
