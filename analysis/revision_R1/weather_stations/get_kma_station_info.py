# Download the station metadata list (관측지점정보) of the KMA Open MET Data Portal (data.kma.go.kr > 데이터 > 메타데이터 > 지점정보).
# Usage: python3 get_kma_station_info.py ASOS|AAOS|AWS
import sys, csv, time, subprocess, datetime
from html.parser import HTMLParser
CLS = {"ASOS": ("SFC01", "종관기상관측"), "AWS": ("SFC02", "방재기상관측"), "AAOS": ("SFC04", "농업기상관측")}
URL = "https://data.kma.go.kr/tmeta/stn/selectStnList.do"
class T(HTMLParser):
    def __init__(self):
        super().__init__(); self.rows = []; self.row = None; self.cell = None; self.in_tbody = False
    def handle_starttag(self, tag, attrs):
        if tag == "tbody": self.in_tbody = True
        elif tag == "tr" and self.in_tbody: self.row = []
        elif tag == "td" and self.row is not None: self.cell = []
    def handle_endtag(self, tag):
        if tag == "tbody": self.in_tbody = False
        elif tag == "td" and self.cell is not None:
            self.row.append(" ".join("".join(self.cell).split())); self.cell = None
        elif tag == "tr" and self.row is not None:
            self.rows.append(self.row); self.row = None
    def handle_data(self, data):
        if self.cell is not None: self.cell.append(data)
def page(code, idx):
    data = f"fileType=&pageIndex={idx}&schListCnt=100&mddlClssCd={code}&stnIds=&serviceSe=F00101&txtStnNm=&txtElementNm=&dTreeId=&gTreeId=&mddlClssCdDiff=&pgmNo=&btnStn="
    out = subprocess.run(["curl", "-s", "-m", "60", "-X", "POST", URL, "--data", data], capture_output=True, timeout=90).stdout.decode("utf-8", "replace")
    p = T(); p.feed(out)
    return [r[:8] for r in p.rows if len(r) >= 8 and r[0].isdigit()]
key = sys.argv[1]; code, name = CLS[key]; rows = []; i = 1
while i <= 60:
    r = page(code, i); rows += r; print(key, "page", i, "rows", len(r), flush=True)
    if len(r) < 100: break
    i += 1; time.sleep(0.5)
fn = f"KMA_station_info_{key}_{datetime.date.today():%Y%m%d}.csv"
with open(fn, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f); w.writerow(["분류", "지점번호", "시작일", "종료일", "지점명", "지점주소", "위도", "경도", "관측장소 해발고도(m)"])
    for r in rows: w.writerow([name] + r)
print("written", fn, len(rows), "rows;", len({r[0] for r in rows}), "station numbers")
