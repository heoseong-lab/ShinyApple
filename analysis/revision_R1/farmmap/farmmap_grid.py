# farmmap_grid.py - Farm Map (EPIS; vworld FARM_MAP_A/B.zip) -> farmland area per 0.01-degree cell, joined with the CIRG rasters
#   Reads the layers straight from the zip files (nothing is unpacked). Each parcel is assigned to the cell that contains the
#   center of its bounding box; AREA (m2) is the attribute of the source. Run: python3 farmmap_grid.py
import zipfile, struct, os, json, time, sys
import numpy as np, pyproj, rasterio
B = os.path.expanduser('~/mnt/Climate_change_20260824'); D = B + '/landcover/farmmap'; OUT = D + '/derived'; os.makedirs(OUT, exist_ok=True)
NR, NC = 601, 751; tr = pyproj.Transformer.from_crs(5179, 4326, always_xy=True); t0 = time.time()
def log(*a):
    print(f'[{time.time()-t0:6.0f}s]', *a, flush=True)
area = {}; names = {}; tot = {}; orch_sgg = {}; vd = {}; itp = {}; nrec_all = 0; nnull = 0; nout = 0
orch_main = np.zeros(NR * NC); orch_gb = np.zeros(NR * NC); farm_main = np.zeros(NR * NC)
for zn, layers in (('FARM_MAP_A.zip', range(1, 6)), ('FARM_MAP_B.zip', range(6, 10))):
    z = zipfile.ZipFile(D + '/' + zn)
    for k in layers:
        dbf = z.read(f'FARM_{k}.dbf'); nrec, hlen, rlen = struct.unpack('<IHH', dbf[4:12]); pos = {}; off = 1
        for i in range(32, hlen - 1, 32):
            d = dbf[i:i + 32]
            if d[0] == 0x0D: break
            pos[d[:11].split(b'\x00')[0].decode()] = (off, d[16]); off += d[16]
        A = np.frombuffer(dbf, dtype=np.uint8, count=nrec * rlen, offset=hlen).reshape(nrec, rlen)
        col = lambda n, l=None: np.ascontiguousarray(A[:, pos[n][0]:pos[n][0] + (l or pos[n][1])]).view(f'S{l or pos[n][1]}').ravel()
        code = col('INTPR_CD'); sido = col('LGL_EMD_CD', 2); sgg = col('LGL_EMD_CD', 5); ar = np.char.strip(col('AREA')).astype(np.float64)
        nm = col('INTPR_NM'); vy = col('VDPT_YR', 4); iy = col('ITPINP_DE', 4)
        for c in np.unique(code):
            if c not in names: names[c] = nm[np.argmax(code == c)].decode('cp949', 'replace').strip()
        offs = np.frombuffer(z.read(f'FARM_{k}.shx'), dtype='>i4', offset=100).reshape(-1, 2)[:, 0].astype(np.int64) * 2
        shp = np.frombuffer(z.read(f'FARM_{k}.shp'), dtype=np.uint8); assert len(offs) == nrec, (len(offs), nrec)
        x = np.empty(nrec); y = np.empty(nrec); st = np.empty(nrec, dtype=np.int32)
        for a in range(0, nrec, 200000):
            o = offs[a:a + 200000]; g = shp[(o[:, None] + 8 + np.arange(36)).ravel()].reshape(-1, 36)
            st[a:a + 200000] = np.ascontiguousarray(g[:, :4]).view('<i4').ravel(); bb = np.ascontiguousarray(g[:, 4:]).view('<f8')
            x[a:a + 200000] = (bb[:, 0] + bb[:, 2]) / 2; y[a:a + 200000] = (bb[:, 1] + bb[:, 3]) / 2
        ok = st != 0; nnull += int((~ok).sum()); lon, lat = tr.transform(x, y)
        r = np.rint((39.0 - lat) / 0.01).astype(np.int64); c_ = np.rint((lon - 124.5) / 0.01).astype(np.int64)
        inb = ok & (r >= 0) & (r < NR) & (c_ >= 0) & (c_ < NC) & np.isfinite(ar); nout += int((ok & ~inb).sum()); idx = r * NC + c_
        for c in np.unique(code):
            m = inb & (code == c); area.setdefault(c, np.zeros(NR * NC)); area[c] += np.bincount(idx[m], weights=ar[m], minlength=NR * NC)
        key = np.char.add(sido, code); u, inv = np.unique(key, return_inverse=True); s = np.bincount(inv, weights=np.where(np.isfinite(ar), ar, 0))
        for kk, v in zip(u, s): tot[kk.decode()] = tot.get(kk.decode(), 0) + float(v)
        mo = inb & (code == b'03'); u, inv = np.unique(sgg[mo], return_inverse=True); s = np.bincount(inv, weights=ar[mo])
        for kk, v in zip(u, s): orch_sgg[kk.decode()] = orch_sgg.get(kk.decode(), 0) + float(v)
        for dct, arr in ((vd, vy), (itp, iy)):
            u, inv = np.unique(arr, return_inverse=True); s = np.bincount(inv, weights=np.where(np.isfinite(ar), ar, 0))
            for kk, v in zip(u, s): dct[kk.decode('ascii', 'replace')] = dct.get(kk.decode('ascii', 'replace'), 0) + float(v)
        mm = mo & (sido != b'50'); orch_main += np.bincount(idx[mm], weights=ar[mm], minlength=NR * NC)
        mg = mo & (sido == b'47'); orch_gb += np.bincount(idx[mg], weights=ar[mg], minlength=NR * NC)
        mf = inb & np.isin(code, [b'01', b'02', b'03', b'04']) & (sido != b'50'); farm_main += np.bincount(idx[mf], weights=ar[mf], minlength=NR * NC)
        nrec_all += nrec; log(f'FARM_{k}: {nrec} records, sido {sorted(set(sido.tolist()))[:6]}'); del dbf, A, shp, code, sido, sgg, ar, nm, x, y, st
log('classes', {k.decode(): v for k, v in names.items()}, 'records', nrec_all, 'null shapes', nnull, 'outside grid', nout)
json.dump({'records': nrec_all, 'null_shapes': nnull, 'outside_grid': nout, 'classes': {k.decode(): v for k, v in names.items()},
           'area_ha_by_sido_class': {k: round(v / 1e4, 1) for k, v in sorted(tot.items())},
           'orchard_ha_by_sigungu': {k: round(v / 1e4, 1) for k, v in sorted(orch_sgg.items(), key=lambda kv: -kv[1])},
           'area_ha_by_image_year': {k: round(v / 1e4) for k, v in sorted(vd.items())}, 'area_ha_by_interpretation_year': {k: round(v / 1e4) for k, v in sorted(itp.items())}},
          open(OUT + '/farmmap_summary.json', 'w'), ensure_ascii=False, indent=1)
# ---- CIRG rasters: 20-year means
R = B + '/04_CIRG/predicted_rasters'; F = {}
for ssp in ('SSP126', 'SSP245', 'SSP370', 'SSP585'):
    for p0, p1 in ((2021, 2040), (2081, 2100)):
        acc = np.zeros((NR, NC))
        for yr in range(p0, p1 + 1):
            with rasterio.open(f'{R}/CIRG_{ssp}_{yr}.tif') as s: acc += s.read(1).astype(np.float64)
        F[f'{ssp}_{p0}'] = (acc / (p1 - p0 + 1)).ravel()
    log('rasters', ssp)
land = np.isfinite(F['SSP585_2081']); rr, cc = np.divmod(np.arange(NR * NC), NC); lat = 39.0 - 0.01 * rr; lon = 124.5 + 0.01 * cc
keep = land | (farm_main > 0) | (area.get(b'03', np.zeros(1)).sum() > 0) & (area[b'03'] > 0)
cols = ['row', 'col', 'lon', 'lat', 'land'] + [f'area_m2_{k.decode()}' for k in sorted(area)] + ['orchard_m2_mainland', 'orchard_m2_gyeongbuk', 'farmland_m2_mainland'] + [f'cirg_{k}' for k in F]
M = np.column_stack([rr, cc, lon, lat, land.astype(int)] + [area[k] for k in sorted(area)] + [orch_main, orch_gb, farm_main] + [F[k] for k in F])[keep]
np.savetxt(OUT + '/farmmap_cell_area_cirg.csv', M, delimiter=',', header=','.join(cols), comments='',
           fmt=['%d', '%d', '%.2f', '%.2f', '%d'] + ['%.0f'] * (len(area) + 3) + ['%.4f'] * len(F))
log('wrote csv', M.shape, 'orchard mainland ha', round(orch_main.sum() / 1e4), 'on land cells', round(orch_main[land].sum() / 1e4), 'gyeongbuk', round(orch_gb.sum() / 1e4), 'farmland mainland ha', round(farm_main.sum() / 1e4))
log('DONE')
