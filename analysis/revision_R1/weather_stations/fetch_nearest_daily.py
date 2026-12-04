# Daily records (April-October, 2017-2025) of the ASOS stations nearest the sites, from the public pages of weather.go.kr; cached in daily_cache.json.
import re, subprocess, time, json, os, sys
STNS = [278, 272, 248, 284, 127, 95, 98]
cache = "daily_cache.json"; data = json.load(open(cache)) if os.path.exists(cache) else {}
t0 = time.time(); todo = [(s, y, m) for s in STNS for y in range(2017, 2026) for m in range(4, 11) if f"{s}-{y}-{m:02d}" not in data]
print("to fetch:", len(todo), flush=True)
pat = re.compile(r"평균기온:\s*(-?[\d.]*)\s*℃?\s*최고기온:\s*(-?[\d.]*)\s*℃?\s*최저기온:\s*(-?[\d.]*)\s*℃?\s*평균운량:\s*[-\d.]*\s*일강수량:\s*([-\d.]*)")
n = 0
for s, y, m in todo:
    if time.time() - t0 > 150: break
    url = f"https://www.weather.go.kr/w/weather/land/past-obs/obs-by-day.do?stn={s}&yy={y}&mm={m}&obs=1"
    h = subprocess.run(["curl", "-s", "-L", "-m", "30", url], capture_output=True, timeout=45).stdout.decode("utf-8", "replace")
    vals = pat.findall(" ".join(re.sub(r"<[^>]+>", " ", h).split()))
    if len(vals) >= 28: data[f"{s}-{y}-{m:02d}"] = vals; n += 1
    else: print("short page", s, y, m, len(vals), flush=True)
    time.sleep(0.15)
json.dump(data, open(cache, "w"))
print("fetched", n, "| cached months", len(data), "| remaining", len(todo) - n, "| sec", round(time.time() - t0))
