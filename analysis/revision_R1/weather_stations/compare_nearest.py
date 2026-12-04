# Difference between the series used for calibration and the nearest ASOS station (three sample months; public daily records of weather.go.kr).
import csv, re, subprocess, time, os
W = os.path.expanduser("~/mnt/Climate_change_20260824/00_Common/weather_data_all_v4.csv")
near = {"Gunwi": [278], "Yeongju": [272], "Jangsu": [248], "Geochang": [284], "Chungju": [127], "Pocheon": [95, 98]}
months = [(2017, 1), (2021, 8), (2025, 7)]
obs = {(r["Region"], r["date"]): r for r in csv.DictReader(open(W, encoding="utf-8-sig"))}
def f(x):
    try: return float(x)
    except: return None
for site, lst in near.items():
    for stn in lst:
        d = {"avg_temp": [], "max_temp": [], "min_temp": []}
        for yy, mm in months:
            url = f"https://www.weather.go.kr/w/weather/land/past-obs/obs-by-day.do?stn={stn}&yy={yy}&mm={mm}&obs=1"
            h = subprocess.run(["curl", "-s", "-L", "-m", "40", url], capture_output=True, timeout=60).stdout.decode("utf-8", "replace")
            t = " ".join(re.sub(r"<[^>]+>", " ", h).split()); time.sleep(0.3)
            for day, v in enumerate(re.findall(r"평균기온:\s*(-?[\d.]*)\s*℃?\s*최고기온:\s*(-?[\d.]*)\s*℃?\s*최저기온:\s*(-?[\d.]*)\s*℃?", t), 1):
                o = obs.get((site, f"{yy}-{mm:02d}-{day:02d}"))
                if not o: continue
                for k, x in zip(d, v):
                    if f(x) is not None: d[k].append(f(o[k]) - f(x))
        print(f"{site:9s} used series minus nearest ASOS stn {stn}: n {len(d['avg_temp'])} | mean diff Tavg {sum(d['avg_temp'])/len(d['avg_temp']):+.2f} | Tmax {sum(d['max_temp'])/len(d['max_temp']):+.2f} | Tmin {sum(d['min_temp'])/len(d['min_temp']):+.2f} °C", flush=True)
