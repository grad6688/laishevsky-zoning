# -*- coding: utf-8 -*-
"""Direct check: does Landsat LST increase with asp_f (S-facing) across steep agri cells?"""
import numpy as np, pandas as pd, os
import rasterio
from rasterio.warp import reproject, Resampling
from rasterio.transform import Affine
from rasterio.windows import from_bounds
from pyproj import Transformer
from pystac_client import Client
import planetary_computer as pc

L = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCR = os.path.join(L, 'scripts')

def to_grid(a, wtr, src_crs, rows, cols, tr):
    out = np.full((rows, cols), np.nan, 'float32')
    af = np.ma.filled(a.astype('float32'), np.nan)
    reproject(af, out, src_transform=wtr, src_crs=src_crs, src_nodata=np.nan,
              dst_transform=tr, dst_crs='EPSG:32639', dst_nodata=np.nan,
              resampling=Resampling.average)
    return out

Z = np.load(f'{SCR}/grid_static.npz')
agri, slope, aspect, dem = Z['mask_agri'], Z['slope'], Z['aspect'], Z['dem']
rows, cols = agri.shape
tr = Affine(*Z['transform'])
steep = agri & (slope >= 2.0)
asp_f = Z['asp_f']

# solar geometry: expected skin-warming ~ cos(az_sun - aspect); use monthly mean sun az at ~10:15 local
# June sun az ~ 140 deg, Sep ~ 165, so all scenes should show S-facing warmer if physics holds.

dates_want = ['2020-06-09','2021-07-25','2022-08-12','2023-06-21','2024-08-28','2025-07-30']
cat = Client.open('https://planetarycomputer.microsoft.com/api/stac/v1')
items = list(cat.search(collections=['landsat-c2-l2'], bbox=[48.9,55.15,50.05,55.75],
    datetime='2020-06-01/2025-09-30', query={'eo:cloud_cover':{'lt':10}}).items())
byd = {}
for it in items:
    byd[it.datetime.strftime('%Y-%m-%d')] = it

lam_um, rho = 10.895, 1.438e-2
for d in dates_want:
    it = byd.get(d)
    while it is not None and 'lwir11' not in it.assets:
        cand = [(abs((pd.Timestamp(dd)-pd.Timestamp(d)).days), dd, itx) for dd, itx in byd.items()
                if itx is not it and 'lwir11' in itx.assets]
        if not cand: it = None; break
        _, d, it = sorted(cand)[0]
    if it is None: continue
    if it is None:
        # nearest within 3 days
        cand = [(abs((pd.Timestamp(dd)-pd.Timestamp(d)).days), dd, itx) for dd, itx in byd.items()]
        _, d, it = sorted(cand)[0]
    with rasterio.open(pc.sign(it.assets['qa_pixel'].href)) as qsrc:
        tf = Transformer.from_crs('EPSG:4326', qsrc.crs, always_xy=True)
        b = [tf.transform(48.9,55.15), tf.transform(50.05,55.75)]
        win = from_bounds(min(x[0] for x in b), min(x[1] for x in b),
                          max(x[0] for x in b), max(x[1] for x in b),
                          transform=qsrc.transform).round_offsets().round_lengths()
        qa = qsrc.read(1, window=win)
        qwtr = qsrc.window_transform(win)
        clear = (qa & 0b0000_0000_0001_1110) == 0
        qaG = to_grid(np.ma.MaskedArray(np.where(clear,1.0,np.nan).astype('float32')), qwtr, qsrc.crs, rows, cols, tr)
    if 'lwir11' not in it.assets:
        print(d, 'NO LWIR', it.id[:30]); continue
    with rasterio.open(pc.sign(it.assets['lwir11'].href)) as tsrc:
        t = tsrc.read(1, window=win, masked=True)
        BT = to_grid(t, tsrc.window_transform(win), tsrc.crs, rows, cols, tr)*0.00341802+149.0
    with rasterio.open(pc.sign(it.assets['emis'].href)) as esrc:
        e = esrc.read(1, window=win, masked=True)
        em = to_grid(e, esrc.window_transform(win), esrc.crs, rows, cols, tr)/10000.0
    lst = BT/(1.0+(BT*lam_um*1e-6/rho)*np.log(np.clip(em,0.85,1.0)))-273.15
    lst[qaG<0.9] = np.nan
    lst[(lst < -5) | (lst > 50)] = np.nan
    m = steep & np.isfinite(lst)
    x = asp_f[m]; y = lst[m]
    # robust linear fit y ~ x
    k = np.isfinite(x)&np.isfinite(y)
    if k.sum() < 300: print(d, 'TOO FEW', k.sum()); continue
    A = np.vstack([x[k], np.ones(k.sum())]).T
    coef, *_ = np.linalg.lstsq(A, y[k], rcond=None)
    # also correlation with dem to see elevation signal
    print(d, it.id[:22], 'slope dLST/dasp_f = %.3f C' % coef[0], 'n=%d' % k.sum(),
          'LST range %.1f..%.1f' % (np.nanmin(lst[m]), np.nanmax(lst[m])))
