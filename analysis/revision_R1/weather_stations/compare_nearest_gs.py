# Calibration series (weather_data_all_v4.csv) minus the nearest ASOS station, growing season (DOY 112-302) and coloring period (DOY 262-302), 2017-2025.
import csv, json, os, datetime, statistics as st
W = os.path.expanduser("~/mnt/Climate_change_20260824/00_Common/weather_data_all_v4.csv")
near = {"Gunwi": (278, "Uiseong"), "Yeongju": (272, "Yeongju"), "Jangsu": (248, "Jangsu"), "Geochang": (284, "Geochang"), "Chungju": (127, "Chungju"), "Pocheon": (95, "Cheorwon"), "Pocheon*": (98, "Dongducheon")}
data = json.load(open("daily_cache.json"))
obs = {(r["Region"], r["date"]): r for r in csv.DictReader(open(W, encoding="utf-8-sig"))}
def f(x):
    try: return float(x)
    except: return None
out = [["site", "nearest_station", "station_no", "window", "n_days", "n_missing_station_days", "used_minus_nearest_Tmean", "used_minus_nearest_Tmax", "used_minus_nearest_Tmin", "min_yearly_dTmean", "max_yearly_dTmean", "used_precip_mm_per_season", "nearest_precip_mm_per_season"]]
for site, (stn, nm) in near.items():
    reg = site.rstrip("*")
    for win, (a, b) in {"growing season (DOY 112-302)": (112, 302), "coloring period (DOY 262-302)": (262, 302)}.items():
        d = {"avg_temp": [], "max_temp": [], "min_temp": []}; miss = 0; yearly = {}; pu = pn = 0.0
        for y in range(2017, 2026):
            for doy in range(a, b + 1):
                dt = datetime.date(y, 1, 1) + datetime.timedelta(doy - 1)
                vals = data.get(f"{stn}-{y}-{dt.month:02d}"); o = obs[(reg, dt.isoformat())]
                v = vals[dt.day - 1] if vals and len(vals) >= dt.day else None
                if v is None or f(v[0]) is None or f(v[1]) is None or f(v[2]) is None: miss += 1; continue
                for k, x in zip(d, v[:3]): d[k].append(f(o[k]) - f(x))
                yearly.setdefault(y, []).append(f(o["avg_temp"]) - f(v[0]))
                pu += f(o["precipitation"]) or 0.0; pn += f(v[3]) or 0.0
        ym = [st.mean(v) for v in yearly.values()]
        out.append([site, nm, stn, win, len(d["avg_temp"]), miss, round(st.mean(d["avg_temp"]), 2), round(st.mean(d["max_temp"]), 2), round(st.mean(d["min_temp"]), 2), round(min(ym), 2), round(max(ym), 2), round(pu / 9), round(pn / 9)])
with open("used_vs_nearest_station_2017_2025.csv", "w", newline="", encoding="utf-8-sig") as fo: csv.writer(fo).writerows(out)
for r in out: print(*r, sep=" | ")
