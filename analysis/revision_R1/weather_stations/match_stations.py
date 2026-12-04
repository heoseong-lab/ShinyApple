# Identify the KMA ASOS station behind each "Region" series of 00_Common/weather_data_all_v4.csv
# by comparing daily mean, maximum and minimum temperature and precipitation with the public daily records of weather.go.kr.
import csv, re, subprocess, sys, time, os
W = os.path.expanduser("~/mnt/Climate_change_20260824/00_Common/weather_data_all_v4.csv")
obs = {}
for r in csv.DictReader(open(W, encoding="utf-8-sig")):
    obs[(r["Region"], r["date"])] = (r["avg_temp"], r["max_temp"], r["min_temp"], r["precipitation"])
def f(x):
    try: return round(float(x), 1)
    except: return None
def month(stn, yy, mm):
    url = f"https://www.weather.go.kr/w/weather/land/past-obs/obs-by-day.do?stn={stn}&yy={yy}&mm={mm}&obs=1"
    h = subprocess.run(["curl", "-s", "-L", "-m", "40", url], capture_output=True, timeout=60).stdout.decode("utf-8", "replace")
    t = re.sub(r"<[^>]+>", " ", h); t = " ".join(t.split())
    vals = re.findall(r"평균기온:\s*(-?[\d.]*)\s*℃?\s*최고기온:\s*(-?[\d.]*)\s*℃?\s*최저기온:\s*(-?[\d.]*)\s*℃?\s*평균운량:\s*[-\d.]*\s*일강수량:\s*([-\d.]*)", t)
    name = re.search(r"([가-힣A-Za-z()]+)\(유\)/\s*%d년 %d월" % (yy, mm), t)
    return vals, (name.group(1) if name else "?")
cands = {"Gunwi": [278, 279, 143, 136], "Cheongsong": [276, 277, 278], "Yeongju": [272, 136, 271], "Jangsu": [248, 244], "Geochang": [284, 264],
         "Chungju": [127, 221], "Pocheon": [95, 98, 99], "Hwaseong": [119, 112, 108]}
months = [(2017, 1), (2021, 8), (2025, 7)]
only = sys.argv[1:] or list(cands)
for site in only:
    for stn in cands[site]:
        tot = hit_t = hit_all = 0; nm = "?"; mad = []
        for yy, mm in months:
            vals, nm = month(stn, yy, mm); time.sleep(0.4)
            for d, v in enumerate(vals, 1):
                o = obs.get((site, f"{yy}-{mm:02d}-{d:02d}"))
                if not o or f(v[0]) is None: continue
                tot += 1
                tm = all(f(a) == f(b) for a, b in zip(v[:3], o[:3]))
                pm = (f(v[3]) or 0.0) == (f(o[3]) or 0.0)
                hit_t += tm; hit_all += tm and pm
                mad.append(abs(f(v[0]) - f(o[0])))
        print(f"{site:11s} stn {stn:3d} {nm:6s} days {tot:3d} | T(avg,max,min) identical {hit_t:3d} | T and precip identical {hit_all:3d} | mean |dTavg| {sum(mad)/max(len(mad),1):.2f}", flush=True)
