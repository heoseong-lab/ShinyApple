import numpy as np, json, os, csv
OUT = os.path.expanduser('~/mnt/Climate_change_20260824/landcover/farmmap/derived')
S = json.load(open(OUT + '/farmmap_summary.json'))
print('image year (ha):', S['area_ha_by_image_year']); print('interp year (ha):', S['area_ha_by_interpretation_year'])
t = S['area_ha_by_sido_class']; cls = {}
for k, v in t.items(): cls[k[2:]] = cls.get(k[2:], 0) + v
print('class totals ha:', {k: round(v) for k, v in cls.items()}, '| orchard by sido:', {k[:2]: round(v) for k, v in t.items() if k.endswith('03')})
print('top orchard sigungu:', list(S['orchard_ha_by_sigungu'].items())[:14])
d = np.genfromtxt(OUT + '/farmmap_cell_area_cirg.csv', delimiter=',', names=True)
land = d['land'] == 1; lat = d['lat']; W = {'land_cells': land * 1.0, 'land_coslat': land * np.cos(np.deg2rad(lat)), 'land_coslat_mainland': land * (lat >= 33.9) * np.cos(np.deg2rad(lat)),
     'farmland': d['farmland_m2_mainland'] * land, 'orchard': d['orchard_m2_mainland'] * land, 'orchard_gyeongbuk': d['orchard_m2_gyeongbuk'] * land}
rows = []
for wn, w in W.items():
    for ssp in ('SSP126', 'SSP245', 'SSP370', 'SSP585'):
        for p in ('2021', '2081'):
            v = np.nan_to_num(d[f'cirg_{ssp}_{p}'], nan=-9); ws = w.sum(); r = {'weight': wn, 'ssp': ssp, 'period': p, 'mean': (w * v).sum() / ws}
            for th in (1.2, 1.4, 1.6, 2.0): r[f'ge{th}'] = 100 * w[v >= th].sum() / ws
            for th in (0.8, 0.9, 1.0, 1.1, 1.2): r[f'lt{th}'] = 100 * w[(v < th)].sum() / ws
            rows.append(r)
with open(OUT + '/farmmap_cirg_stats.csv', 'w', newline='') as f:
    wr = csv.DictWriter(f, fieldnames=list(rows[0])); wr.writeheader(); [wr.writerow({k: (round(x, 4) if isinstance(x, float) else x) for k, x in r.items()}) for r in rows]
for r in rows:
    if r['weight'] in ('land_cells', 'land_coslat') and r['ssp'] != 'SSP585': continue
    print(f"{r['weight'][:14]:14s} {r['ssp']} {r['period']} mean {r['mean']:.3f} | ge1.2 {r['ge1.2']:5.1f} ge1.4 {r['ge1.4']:5.1f} ge1.6 {r['ge1.6']:5.2f} ge2.0 {r['ge2.0']:5.2f} | lt1.0 {r['lt1.0']:5.1f} lt1.1 {r['lt1.1']:5.1f} lt1.2 {r['lt1.2']:5.1f} lt0.9 {r['lt0.9']:4.1f}")
