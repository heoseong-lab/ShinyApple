# Days on which weather_data_all_v4.csv holds values that are not at the native precision of the station record: what does the public record show?
import csv, re, subprocess, os, time
W = os.path.expanduser("~/mnt/Climate_change_20260824/00_Common/weather_data_all_v4.csv")
obs = {(r["Region"], r["date"]): r for r in csv.DictReader(open(W, encoding="utf-8-sig"))}
days = [("Geochang", 192, "2018-01-13"), ("Geochang", 192, "2018-10-19"), ("Geochang", 192, "2022-10-24"), ("Geochang", 192, "2022-10-25"), ("Cheongsong", 276, "2020-11-26")]
pat = re.compile(r"평균기온:\s*(-?[\d.]*)\s*℃?\s*최고기온:\s*(-?[\d.]*)\s*℃?\s*최저기온:\s*(-?[\d.]*)\s*℃?\s*평균운량:\s*([-\d.]*)\s*일강수량:\s*([-\d.]*)")
cache = {}
for site, stn, d in days:
    y, m, dd = int(d[:4]), int(d[5:7]), int(d[8:])
    if (stn, y, m) not in cache:
        url = f"https://www.weather.go.kr/w/weather/land/past-obs/obs-by-day.do?stn={stn}&yy={y}&mm={m}&obs=1"
        h = subprocess.run(["curl", "-s", "-L", "-m", "40", url], capture_output=True, timeout=60).stdout.decode("utf-8", "replace")
        cache[(stn, y, m)] = pat.findall(" ".join(re.sub(r"<[^>]+>", " ", h).split())); time.sleep(0.3)
    vals = cache[(stn, y, m)]
    for k in (dd - 1, dd, dd + 1):
        dk = f"{y}-{m:02d}-{k:02d}"; o = obs.get((site, dk)); v = vals[k - 1] if 0 < k <= len(vals) else None
        print(site, stn, dk, "| file:", (o["avg_temp"], o["max_temp"], o["min_temp"], o["solar_radiation"], o["precipitation"]) if o else None, "| public (Tavg, Tmax, Tmin, cloud, precip):", v, "<== non-native in file" if dk == d else "")
    print(len(vals), "days listed for", stn, y, m)
