# Nearest KMA stations to the eight calibration sites (great-circle distance).
import csv, math, glob
sites = [("Gunwi", 36.24, 128.57, 81), ("Cheongsong", 36.43, 129.16, 636), ("Yeongju", 36.81, 128.62, 135), ("Jangsu", 35.65, 127.52, 419),
         ("Geochang", 35.67, 127.91, 220), ("Chungju", 36.97, 127.99, 148), ("Pocheon", 38.11, 127.20, 217), ("Pocheon(37.8921)", 37.8921, 127.20, None), ("Hwaseong", 37.20, 126.82, 46)]
def hav(a, b, c, d):
    R = 6371.0088; p1, p2 = math.radians(a), math.radians(c); dl = math.radians(d - b)
    h = math.sin((p2 - p1) / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * R * math.asin(math.sqrt(h))
out = []
for key in ("ASOS", "AAOS", "AWS"):
    rows = list(csv.DictReader(open(glob.glob(f"KMA_station_info_{key}_*.csv")[0], encoding="utf-8-sig")))
    cur = [r for r in rows if r["종료일"] == "" and r["위도"] and r["경도"]]
    for nm, la, lo, el in sites:
        d = sorted(((hav(la, lo, float(r["위도"]), float(r["경도"])), r) for r in cur), key=lambda t: t[0])[:3]
        for rank, (dist, r) in enumerate(d, 1):
            out.append([nm, key, rank, r["지점번호"], r["지점명"], r["시작일"], r["위도"], r["경도"], r["관측장소 해발고도(m)"], f"{dist:.1f}", r["지점주소"]])
with open("nearest_stations_to_sites.csv", "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f); w.writerow(["site", "network", "rank", "station_no", "station_name", "start_date", "lat", "lon", "station_elev_m", "distance_km", "address"]); w.writerows(out)
for r in out:
    if r[1] != "AWS" or r[2] == 1: print(*r[:10], sep=" | ")
