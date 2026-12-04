# Compare every Region series of weather_data_all_v4.csv with every current ASOS station for one month (public daily records of weather.go.kr).
import csv, re, subprocess, sys, time, os, json, glob
W = os.path.expanduser("~/mnt/Climate_change_20260824/00_Common/weather_data_all_v4.csv")
yy, mm = int(sys.argv[1]), int(sys.argv[2]); part = sys.argv[3] if len(sys.argv) > 3 else "all"
obs = {}
for r in csv.DictReader(open(W, encoding="utf-8-sig")):
    if r["date"].startswith(f"{yy}-{mm:02d}-"): obs.setdefault(r["Region"], {})[int(r["date"][8:])] = (r["avg_temp"], r["max_temp"], r["min_temp"], r["precipitation"])
def f(x):
    try: return round(float(x), 1)
    except: return None
stns = sorted({(int(r["지점번호"]), r["지점명"]) for r in csv.DictReader(open(glob.glob("KMA_station_info_ASOS_*.csv")[0], encoding="utf-8-sig")) if r["종료일"] == ""})
cache = f"/tmp/asos_{yy}_{mm:02d}.json"; data = json.load(open(cache)) if os.path.exists(cache) else {}
half = len(stns) // 2; todo = stns if part == "all" else (stns[:half] if part == "a" else stns[half:])
for no, nm in todo:
    if str(no) in data: continue
    url = f"https://www.weather.go.kr/w/weather/land/past-obs/obs-by-day.do?stn={no}&yy={yy}&mm={mm}&obs=1"
    h = subprocess.run(["curl", "-s", "-L", "-m", "40", url], capture_output=True, timeout=60).stdout.decode("utf-8", "replace")
    t = " ".join(re.sub(r"<[^>]+>", " ", h).split())
    data[str(no)] = re.findall(r"평균기온:\s*(-?[\d.]*)\s*℃?\s*최고기온:\s*(-?[\d.]*)\s*℃?\s*최저기온:\s*(-?[\d.]*)\s*℃?\s*평균운량:\s*[-\d.]*\s*일강수량:\s*([-\d.]*)", t)
    json.dump(data, open(cache, "w")); time.sleep(0.3)
print("stations cached:", len(data), "of", len(stns))
names = dict(stns)
for site, o in obs.items():
    res = []
    for no, vals in data.items():
        n = hit = 0; mad = 0.0
        for d, v in enumerate(vals, 1):
            if d not in o or f(v[0]) is None: continue
            n += 1; hit += all(f(a) == f(b) for a, b in zip(v[:3], o[d][:3])); mad += abs(f(v[0]) - f(o[d][0]))
        if n: res.append((hit, -mad / n, no, n))
    res.sort(reverse=True)
    print(f"{site:11s}", " ; ".join(f"{no} {names.get(int(no), '?')} identical {h}/{n} mad {-m:.2f}" for h, m, no, n in res[:3]))
