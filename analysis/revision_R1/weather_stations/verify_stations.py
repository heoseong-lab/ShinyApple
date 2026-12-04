# Verify the identified ASOS station of each Region over one month of every year 2017-2025 and write the summary table.
import csv, re, subprocess, time, os, math, glob
W = os.path.expanduser("~/mnt/Climate_change_20260824/00_Common/weather_data_all_v4.csv")
pair = {"Gunwi": 136, "Cheongsong": 276, "Yeongju": 136, "Jangsu": 146, "Geochang": 192, "Chungju": 131, "Pocheon": 108, "Hwaseong": 119}
months = [(2017, 3), (2018, 6), (2019, 9), (2020, 12), (2021, 1), (2022, 2), (2023, 5), (2024, 10), (2025, 8)]
obs = {}; rows = list(csv.DictReader(open(W, encoding="utf-8-sig")))
for r in rows: obs[(r["Region"], r["date"])] = r
def f(x):
    try: return round(float(x), 1)
    except: return None
cache = {}
def month(stn, yy, mm):
    if (stn, yy, mm) not in cache:
        url = f"https://www.weather.go.kr/w/weather/land/past-obs/obs-by-day.do?stn={stn}&yy={yy}&mm={mm}&obs=1"
        h = subprocess.run(["curl", "-s", "-L", "-m", "40", url], capture_output=True, timeout=60).stdout.decode("utf-8", "replace")
        t = " ".join(re.sub(r"<[^>]+>", " ", h).split())
        cache[(stn, yy, mm)] = re.findall(r"평균기온:\s*(-?[\d.]*)\s*℃?\s*최고기온:\s*(-?[\d.]*)\s*℃?\s*최저기온:\s*(-?[\d.]*)\s*℃?\s*평균운량:\s*[-\d.]*\s*일강수량:\s*([-\d.]*)", t); time.sleep(0.3)
    return cache[(stn, yy, mm)]
summ = {}
for site, stn in pair.items():
    n = ht = hp = 0; bad = []
    for yy, mm in months:
        for d, v in enumerate(month(stn, yy, mm), 1):
            o = obs.get((site, f"{yy}-{mm:02d}-{d:02d}"))
            if not o or f(v[0]) is None: continue
            n += 1
            tm = f(v[0]) == f(o["avg_temp"]) and f(v[1]) == f(o["max_temp"]) and f(v[2]) == f(o["min_temp"]); pm = (f(v[3]) or 0.0) == (f(o["precipitation"]) or 0.0)
            ht += tm; hp += pm
            if not (tm and pm) and len(bad) < 4: bad.append((f"{yy}-{mm:02d}-{d:02d}", v, (o["avg_temp"], o["max_temp"], o["min_temp"], o["precipitation"])))
    summ[site] = (n, ht, hp); print(f"{site:11s} stn {stn}: days {n} | temperature identical {ht} | precipitation identical {hp}", bad if bad else "", flush=True)
# Gunwi and Yeongju: same series in the calibration table?
g = {r["date"]: r for r in rows if r["Region"] == "Gunwi"}; y = {r["date"]: r for r in rows if r["Region"] == "Yeongju"}
same = sum(all(g[d][k] == y[d][k] for k in ("avg_temp", "max_temp", "min_temp", "solar_radiation", "precipitation")) for d in g)
print("Gunwi vs Yeongju: identical rows", same, "of", len(g))
# station metadata, distance and elevation difference
meta = {}
for r in csv.DictReader(open(glob.glob("KMA_station_info_ASOS_*.csv")[0], encoding="utf-8-sig")): meta.setdefault(int(r["지점번호"]), []).append(r)
sites = {"Gunwi": (36.24, 128.57, 81), "Cheongsong": (36.43, 129.16, 636), "Yeongju": (36.81, 128.62, 135), "Jangsu": (35.65, 127.52, 419), "Geochang": (35.67, 127.91, 220), "Chungju": (36.97, 127.99, 148), "Pocheon": (38.11, 127.20, 217), "Hwaseong": (37.20, 126.82, 46)}
def hav(a, b, c, d):
    R = 6371.0088; p1, p2 = math.radians(a), math.radians(c); dl = math.radians(d - b)
    return 2 * R * math.asin(math.sqrt(math.sin((p2 - p1) / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2))
with open("stations_used_for_calibration.csv", "w", newline="", encoding="utf-8-sig") as fo:
    w = csv.writer(fo); w.writerow(["site", "site_lat", "site_lon", "site_elev_m", "station_no", "station_name", "record_start", "record_end", "station_lat", "station_lon", "station_elev_m", "distance_km", "elev_station_minus_site_m", "days_checked", "days_temperature_identical", "days_precipitation_identical"])
    for site, stn in pair.items():
        la, lo, el = sites[site]
        for r in meta[stn]:
            if r["종료일"] and r["종료일"] < "2017-01-01": continue
            d = hav(la, lo, float(r["위도"]), float(r["경도"])); se = float(r["관측장소 해발고도(m)"])
            w.writerow([site, la, lo, el, stn, r["지점명"], r["시작일"], r["종료일"], r["위도"], r["경도"], se, f"{d:.1f}", f"{se - el:.0f}", *summ[site]])
            print(site, stn, r["지점명"], r["시작일"], r["종료일"] or "present", r["위도"], r["경도"], se, f"dist {d:.1f} km", f"elev diff {se - el:+.0f} m")
