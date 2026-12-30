"""Botanical countries (WGSRPD level 3) as filled polygons in the Equal Earth projection, with matplotlib only."""
import json, numpy as np
from matplotlib.collections import PolyCollection
A1, A2, A3, A4 = 1.340264, -0.081106, 0.000893, 0.003796; M = np.sqrt(3) / 2
def ee(lon, lat):
    lon = np.radians(np.asarray(lon, float)); lat = np.radians(np.asarray(lat, float)); t = np.arcsin(M * np.sin(lat)); t2 = t * t; t6 = t2 ** 3
    x = lon * np.cos(t) / (M * (A1 + 3 * A2 * t2 + t6 * (7 * A3 + 9 * A4 * t2))); y = t * (A1 + A2 * t2 + t6 * (A3 + A4 * t2)); return x, y
_G = {}
def shapes(path):
    if path not in _G:
        out = {}
        for f in json.load(open(path))['features']:
            g = f['geometry']; polys = [g['coordinates']] if g['type'] == 'Polygon' else g['coordinates']
            out[f['properties']['LEVEL3_COD']] = [np.column_stack(ee(*np.array(p[0]).T[:2])) for p in polys if len(p[0]) >= 4]
        _G[path] = out
    return _G[path]
def choropleth(ax, values, path, cmap, vmin, vmax, missing='#e6e6e6', lat_min=-56, lat_max=84):
    """values: dict code -> number. Countries without a value are drawn in the 'missing' colour."""
    S = shapes(path); polys, cols, miss = [], [], []
    for code, rings in S.items():
        if code == 'ANT': continue
        v = values.get(code)
        if v is None or not np.isfinite(v): miss += rings
        else: polys += rings; cols += [v] * len(rings)
    ax.add_collection(PolyCollection(miss, facecolors=missing, edgecolors='white', linewidths=0.15, rasterized=True))
    pc = PolyCollection(polys, array=np.array(cols), cmap=cmap, edgecolors='white', linewidths=0.15, rasterized=True); pc.set_clim(vmin, vmax); ax.add_collection(pc)
    x0, _ = ee(-180, 0); x1, _ = ee(180, 0); _, y0 = ee(0, lat_min); _, y1 = ee(0, lat_max)
    ax.set_xlim(x0, x1); ax.set_ylim(y0, y1); ax.set_aspect('equal'); ax.axis('off'); return pc
