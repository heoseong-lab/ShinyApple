# fill_tamax_ssp126.py - gap-filling of the SSP1-2.6 daily maximum temperature (TAMAX) of 2039 and 2040
#   2039: the source file is truncated after day 323 (19 November); days 1-323 are kept as they are.
#   2040: the source file is missing.
#   Missing days are reconstructed from the data of the nearest earlier or later year on the same calendar date:
#       TAMAX(year, day) = TA(year, day) + [TAMAX(neighbor, day) - TA(neighbor, day)]
#   i.e. the excess of the daily maximum over the daily mean is taken from the neighboring year and added to the
#   daily mean temperature of the year itself, so that the daily maximum stays consistent with that year's TA and TAMIN.
#   Neighbor: 2038 for 2039 (days 324-365); 2039 for 2040 (1 Jan - 19 Nov; 29 Feb uses 28 Feb); 2041 for 2040 (20 Nov - 31 Dec).
#   The original files are not changed. Output: Review_response_20261201/nc_filled/
import os, glob, sys, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import nc3
R = os.path.expanduser('~/mnt/SSP1-26'); OUT = os.path.expanduser('~/mnt/Climate_change_20260824/Review_response_20261201/nc_filled'); os.makedirs(OUT, exist_ok=True)
NY, NX = 601, 751; NB = NY * NX * 4; MISS = -9990.0; t0 = time.time(); LOG = open(OUT + '/fill_log.txt', 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(f'[{time.time()-t0:5.0f}s]', s, flush=True); LOG.write(s + '\n'); LOG.flush()
def path(var, yr):
    d0 = (yr - 1) // 10 * 10 + 1; return glob.glob(f'{R}/*_{var}_gridraw_daily_{d0}_{d0+9}_nc')[0] + f'/AR6_SSP126_5ENSMN_skorea_{var}_gridraw_daily_{yr}.nc'
H = {}
def begin(var, yr):
    k = (var, yr)
    if k not in H: H[k] = nc3.parse(path(var, yr))
    return [v for v in H[k]['vars'] if v['name'] == var][0]['begin']
def day(var, yr, i): return np.fromfile(path(var, yr), dtype='>f4', count=NY * NX, offset=begin(var, yr) + i * NB)
def tail(var, yr, name):
    v = [v for v in nc3.parse(path(var, yr))['vars'] if v['name'] == name][0]
    with open(path(var, yr), 'rb') as f: f.seek(v['begin']); return f.read(v['vsize'])
def recon(ta, tx_n, ta_n):
    ok = (ta > -9000) & (tx_n > -9000) & (ta_n > -9000); out = np.full(ta.shape, MISS, dtype='>f4'); out[ok] = ta[ok] + (tx_n[ok] - ta_n[ok]); return out, ok
# ---------- check of the method on a complete year: rebuild 2038 from TA 2038 and the 2037 excess
land = day('TA', 2038, 200) > -9000; n = int(land.sum()); s_true = np.zeros(n); s_rec = np.zeros(n); s_copy = np.zeros(n); h_true = np.zeros(n); h_rec = np.zeros(n); h_copy = np.zeros(n); neg = 0
for i in range(111, 302):
    tx = day('TAMAX', 2038, i)[land]; ta = day('TA', 2038, i)[land]; txp = day('TAMAX', 2037, i)[land]; tap = day('TA', 2037, i)[land]; rc = ta + (txp - tap)
    s_true += tx; s_rec += rc; s_copy += txp; h_true += tx >= 33; h_rec += rc >= 33; h_copy += txp >= 33; neg += int(((tx - ta) < 0).sum())
m = lambda a: float(a.mean()); rm = lambda a, b: float(np.sqrt(((a - b) ** 2).mean()))
log('CHECK on 2038 (growing season, days 112-302; land cells %d): TAMAX below TA in source: %d cell-days' % (n, neg))
log('  mean daily maximum (deg C): true %.3f | reconstructed %.3f (cell RMSE %.3f) | plain copy of 2037 %.3f (cell RMSE %.3f)' % (m(s_true / 191), m(s_rec / 191), rm(s_rec / 191, s_true / 191), m(s_copy / 191), rm(s_copy / 191, s_true / 191)))
log('  days at or above 33 deg C: true %.2f | reconstructed %.2f (cell RMSE %.2f) | plain copy of 2037 %.2f (cell RMSE %.2f)' % (m(h_true), m(h_rec), rm(h_rec, h_true), m(h_copy), rm(h_copy, h_true)))
# ---------- 2039: keep days 1-323, rebuild days 324-365 with the 2038 excess
src = path('TAMAX', 2039); b39 = begin('TAMAX', 2039); nfull = (os.path.getsize(src) - b39) // NB; out = OUT + '/' + os.path.basename(src)
assert open(src, 'rb').read(b39) == open(path('TAMAX', 2038), 'rb').read(b39), 'header differs'
with open(out, 'wb') as fo, open(src, 'rb') as fi:
    left = b39 + nfull * NB
    while left > 0:
        buf = fi.read(min(left, 64 << 20)); fo.write(buf); left -= len(buf)
    for i in range(nfull, 365):
        o, ok = recon(day('TA', 2039, i), day('TAMAX', 2038, i), day('TA', 2038, i)); fo.write(o.tobytes())
    fo.write(tail('TA', 2039, 'time')); fo.write(tail('TAMAX', 2038, 'latitude')); fo.write(tail('TAMAX', 2038, 'longitude'))
log('2039: kept days 1-%d, rebuilt days %d-365; size %d (complete file of 2038: %d)' % (nfull, nfull + 1, os.path.getsize(out), os.path.getsize(path('TAMAX', 2038))))
# ---------- 2040 (366 days): excess from 2039 up to 19 Nov, from 2041 afterwards
out = OUT + '/AR6_SSP126_5ENSMN_skorea_TAMAX_gridraw_daily_2040.nc'; b36 = begin('TAMAX', 2036); n39 = 0; n41 = 0
with open(out, 'wb') as fo:
    fo.write(open(path('TAMAX', 2036), 'rb').read(b36))
    for i in range(366):
        j = i if i <= 58 else (58 if i == 59 else i - 1)
        if j < nfull: txn, tan = day('TAMAX', 2039, j), day('TA', 2039, j); n39 += 1
        else: txn, tan = day('TAMAX', 2041, j), day('TA', 2041, j); n41 += 1
        o, ok = recon(day('TA', 2040, i), txn, tan); fo.write(o.tobytes())
    fo.write(tail('TA', 2040, 'time')); fo.write(tail('TAMAX', 2036, 'latitude')); fo.write(tail('TAMAX', 2036, 'longitude'))
log('2040: %d days with the 2039 excess, %d days with the 2041 excess; size %d (complete leap-year file of 2036: %d)' % (n39, n41, os.path.getsize(out), os.path.getsize(path('TAMAX', 2036))))
# ---------- read back
for yr in (2039, 2040):
    f = OUT + f'/AR6_SSP126_5ENSMN_skorea_TAMAX_gridraw_daily_{yr}.nc'; h = nc3.parse(f); v = h['vars'][0]; nd = h['dims'][0][1]; s = 0.0
    for i in range(111, 302): s += float(np.fromfile(f, dtype='>f4', count=NY * NX, offset=v['begin'] + i * NB)[land].mean())
    tv = [x for x in h['vars'] if x['name'] == 'time'][0]; tt = np.fromfile(f, dtype='>f4', count=nd, offset=tv['begin'])
    ta = sum(float(day('TA', yr, i)[land].mean()) for i in range(111, 302)) / 191
    log('%d read back: %d days, time %g..%g (days since 2021-01-01), growing-season mean TAMAX %.3f, mean TA %.3f' % (yr, nd, tt[0], tt[-1], s / 191, ta))
for yr in (2037, 2038, 2041):
    s = sum(float(day('TAMAX', yr, i)[land].mean()) for i in range(111, 302)) / 191; log('%d original: growing-season mean TAMAX %.3f' % (yr, s))
log('DONE')
