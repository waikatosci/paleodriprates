"""
Fig 2 — site map and drip-rate monitoring.

Reads from HS4_SourceData.xlsx:
  05_monitoring     drip-rate series
  Fig2_panelA_geo   site coordinates

and from external/:
  monsoon_fringe_modern_Wang2014.csv   modern summer monsoon northern fringe, digitised
                                       from Wang et al. (2014) Clim. Past 10, Fig. 10

Panel A also uses two third-party gridded inputs, cited not embedded (see external/
and Fig2_panelB): GPCP v2.3 precipitation (precip.mon.mean.nc) and Natural Earth 10m
relief (SR_LR.tif). The 12 plotted monthly rainfall medians are archived on
Fig2_panelB and cross-checked against the netCDF at run time.
"""

import os as _os, sys as _sys
# Resolve everything against the repo root so generate_figures.py can run each script
# from one place, and so a figure run from its own directory behaves identically.
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _ROOT)
_os.chdir(_ROOT)
_os.makedirs('output', exist_ok=True)

import xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from cartopy.mpl.gridliner import LongitudeFormatter, LatitudeFormatter
import numpy as np
import pandas as pd
from scipy.interpolate import interp1d
import matplotlib.image as mpimg

matplotlib.rcParams['font.family'] = 'sans-serif'
matplotlib.rcParams['font.sans-serif'] = ['Arial', 'Helvetica', 'Liberation Sans', 'DejaVu Sans']
matplotlib.rcParams['font.size'] = 7

# ── THE SINGLE SOURCE ────────────────────────────────────────────────────────
SOURCE = 'HS4_SourceData.xlsx'          # canonical workbook
DATA   = 'external'                        # cited gridded products only (see header)
OUT_STEM = 'output/Fig2_site'

# ── AUTHOR-DIRECTED DISPLAY SETTINGS (2026-07-15; unchanged) ─────────────────
LEVELS_MAX   = 12.0
RELIEF_ALPHA = 0.55
RELIEF_VMIN  = 120
RELIEF_VMAX  = 206

COL_MODERN  = '#0D47A1'
# site colours are set with the layout below

# ── read the workbook ────────────────────────────────────────────────────────
def _find_header(sheet, first_col_name):
    """Locate a sheet's header row by name rather than by a hardcoded skiprows.

    Sheets grow notes and provenance blocks above the table as findings accumulate —
    that is the workbook doing its job. Binding to a fixed row number makes every
    script hostage to that; binding to the column name does not. (Learned the hard
    way: a note added to 05_monitoring for Fig 4 broke this script's skiprows=4.)
    """
    raw = pd.read_excel(SOURCE, sheet_name=sheet, header=None)
    hits = raw.index[raw[0].astype(str).str.strip() == first_col_name]
    if len(hits) == 0:
        raise ValueError(f"header '{first_col_name}' not found in sheet '{sheet}'")
    return int(hits[0])


# 05_monitoring is now built on the MASTER (HS4_Drip_discharge.xlsx, mL/min), which
# arrived with the Fig 6 bundle. Fig 2b plots the COUNTED drips/min series, which is a
# different quantity from the master's volumetric mL/min and is carried alongside it in
# 'counted_drips_per_min'. Reading that column keeps this figure byte-identical to the
# shipped one. (Sourcing Fig 2b from the master instead would move the July peak
# 22.8 -> 30.0 drips/min — a real change to a published panel, and an author decision.)
mon = pd.read_excel(SOURCE, sheet_name='05_monitoring',
                    skiprows=_find_header('05_monitoring', 'date'))
mon = mon.dropna(subset=['counted_drips_per_min'])
df = pd.DataFrame({'date': pd.to_datetime(mon['date']),
                   'DR': mon['counted_drips_per_min'].astype(float)})
df['month'] = df['date'].dt.month
median_dr = df.groupby('month')['DR'].median()
print(f'[source] 05_monitoring: {len(df)} drip points, '
      f'{df.date.min():%Y-%m-%d} to {df.date.max():%Y-%m-%d}')

_pb = pd.read_excel(SOURCE, sheet_name='Fig2_panelB',
                    skiprows=_find_header('Fig2_panelB', 'month')).dropna(subset=['month'])
_pb = _pb[_pb['month'].apply(lambda v: isinstance(v, (int, float)))].head(12)
median_precip_book = pd.Series(_pb['median_rainfall_mm_day'].astype(float).values,
                               index=_pb['month'].astype(int).values)

geo = pd.read_excel(SOURCE, sheet_name='Fig2_panelA_geo',
                    skiprows=_find_header('Fig2_panelA_geo', 'site'))
geo = geo.dropna(subset=['site'])
sites = {r['site']: (float(r['lon_E']), float(r['lat_N']))
         for _, r in geo[geo['type'] == 'cave'].iterrows()}
marine_cores = {r['site']: (float(r['lon_E']), float(r['lat_N']))
                for _, r in geo[geo['type'] == 'marine core'].iterrows()}
_lk = geo[geo['type'] == 'lake'].iloc[0]
lake_yoa = (float(_lk['lon_E']), float(_lk['lat_N']))
print(f'[source] Fig2_panelA_geo: {len(sites)} caves, {len(marine_cores)} cores, 1 lake')

# Modern fringe: digitised from the yellow line of Wang et al. (2014) Clim. Past 10,
# 2007-2052, Fig. 10. The earlier hand-set control points (and the Holocene and LGM
# fringes derived from them by fixed latitude shifts) are retired: over East Asia they
# sat ~10-15 deg south of the published modern line.
fringe = pd.read_csv(f'{DATA}/monsoon_fringe_modern_Wang2014.csv', comment='#')
print(f'[source] modern fringe (Wang et al. 2014 Fig. 10): {len(fringe)} points, '
      f'segments {sorted(fringe.segment.unique())}')

# ── GPCP precipitation (cited gridded product; unchanged logic) ──────────────
ds = xr.open_dataset(f'{DATA}/precip.mon.mean.nc', engine='h5netcdf')
precip = ds['precip'].sel(time=slice('1998-01-01', '2025-07-01')).mean(dim='time')
# prime-meridian seam fix (0-360 -> -180..180), as parent
precip = precip.assign_coords(lon=(((precip.lon + 180) % 360) - 180)).sortby('lon')
fine_lat = np.linspace(precip.lat.min().item(), precip.lat.max().item(), num=precip.lat.size * 2)
precip_interp = precip.interp(lat=fine_lat, method='linear')

heshang_lat, heshang_lon = 30.45, 110.417
precip_ts = ds['precip'].sel(time=slice('1998-01-01', '2025-07-01')).sel(
    lat=heshang_lat, lon=heshang_lon, method='nearest')
median_precip = precip_ts.groupby('time.month').median()

# the archived copy must agree with the live derivation
_dev = np.abs(median_precip.values - median_precip_book.reindex(median_precip.month.values).values)
assert _dev.max() < 1e-5, f'workbook rainfall disagrees with netCDF (max dev {_dev.max():.2e})'
print(f'[check] Fig2_panelB rainfall matches netCDF (max dev {_dev.max():.2e})')

# ── figure / map ─────────────────────────────────────────────────────────────
# Layout and type follow the Illustrator pass on the submitted figure (S.F.M.B.):
# printed width 168 mm; tick labels 7 pt; axis and colour-bar labels bold 8 pt; site
# names 7 pt; lower-case bold panel letters; legends beneath the panels.
import ngeo_style as ng
ng.apply_style(final=True)
FS_TICK, FS_LAB, FS_SITE, FS_PANEL = 7, 8, 7, 11
matplotlib.rcParams['axes.labelsize'] = FS_LAB
COL_SITES   = '#00897B'   # teal: turquoise–red pair with the Heshang star is colour-blind safe
COL_HESHANG = '#D32F2F'

W, H = 168.4 / 25.4, 66.0 / 25.4
fig = plt.figure(figsize=(W, H))
ax = fig.add_axes([0.035, 0.30, 0.685, 0.62], projection=ccrs.PlateCarree())
ax.set_extent([-20, 140, 0, 53], crs=ccrs.PlateCarree())

img = mpimg.imread(f'{DATA}/SR_LR.tif')
ny, nx = img.shape[:2]
lon0, lon1, lat0, lat1 = -22, 142, -2, 55
c0, c1 = int((lon0 + 180) / 360 * nx), int((lon1 + 180) / 360 * nx)
r0, r1 = int((90 - lat1) / 180 * ny), int((90 - lat0) / 180 * ny)
ax.imshow(img[r0:r1:2, c0:c1:2], extent=[lon0, lon1, lat0, lat1], origin='upper',
          transform=ccrs.PlateCarree(), alpha=RELIEF_ALPHA, cmap='gray',
          vmin=RELIEF_VMIN, vmax=RELIEF_VMAX)

cmap = plt.cm.Blues
levels = np.arange(0, LEVELS_MAX + 0.25, 0.25)
cf = precip_interp.plot.contourf(ax=ax, transform=ccrs.PlateCarree(), levels=levels,
                                 cmap=cmap, extend='max', alpha=0.5, add_colorbar=False)
cax = fig.add_axes([0.14, 0.27, 0.50, 0.033])
cbar = plt.colorbar(cf, cax=cax, orientation='horizontal', extend='max')
cbar.set_ticks([0, 1.25, 2.5, 3.75, 5, 6.25, 7.5, 8.75, 10, 11.25])
cbar.set_ticklabels(['0', '1.25', '2.5', '3.75', '5', '6.25', '7.5', '8.75', '10', '11.25'])
cbar.ax.tick_params(labelsize=FS_TICK, width=0.6, length=2.5)
cbar.outline.set_linewidth(0.6)
cbar.set_label('Mean Precipitation (mm/day, GPCP 1998-2025)', fontsize=FS_LAB,
               fontweight='bold', labelpad=2)

ax.add_feature(cfeature.COASTLINE, linewidth=0.5)
gl = ax.gridlines(draw_labels=True, linestyle='--', alpha=0.3, linewidth=0.5,
                  xlocs=np.arange(0, 141, 20), ylocs=np.arange(10, 51, 10))
gl.bottom_labels = False
gl.right_labels = False
gl.xformatter = matplotlib.ticker.FuncFormatter(lambda v, _: f'{v:.0f}°E' if v == 120 else f'{v:.0f}°')
gl.yformatter = matplotlib.ticker.FuncFormatter(lambda v, _: f'{v:.0f}°N' if v == 50 else f'{v:.0f}°')
gl.xlabel_style = gl.ylabel_style = {'size': FS_TICK}

# ── modern monsoon fringe (Wang et al. 2014, Fig. 10) ─────────────────────────
modern_line = None
for _seg, _g in fringe.groupby('segment'):
    _l, = ax.plot(_g.lon_E.values, _g.lat_N.values, color=COL_MODERN, linewidth=1.0,
                  linestyle='-', zorder=9, transform=ccrs.PlateCarree(),
                  label='Modern summer monsoon fringe (Wang et al. 2014)')
    modern_line = modern_line or _l

# ── sites ────────────────────────────────────────────────────────────────────
# name on the map: full names where there is room, abbreviations (keyed in the
# legend) where sites crowd; (dx, dy, ha) offsets in degrees
SITE_LABELS = {
    'Soreq Cave': ('Soreq', 1.5, -0.6, 'left'), 'Jeita Cave': ('Jeita', 1.5, 1.4, 'left'),
    'Qunf Cave': ('Qunf', 1.5, -0.8, 'left'), 'Mawmluh Cave': ('Mawmluh', -1.5, 0.6, 'right'),
    'Dongge Cave': ('Dongge', -1.5, 0.5, 'right'), 'Tham Doun Mai Cave': ('TDMC', -1.5, -0.4, 'right'),
    'Sanbao Cave': ('SBC', 1.3, 1.6, 'left'), 'Jiuxian Cave': ('JXC', -1.5, 1.2, 'right'),
    'Hulu Cave': ('HC', 0.5, -3.0, 'left'),
    'Corchia Cave': ('Corchia', 1.2, 2.6, 'right'),
}
for site, coord in sites.items():
    if site == 'Heshang Cave':
        heshang_handle = ax.scatter(*coord, marker='*', s=75, color=COL_HESHANG,
                                    edgecolor='white', linewidths=0.4, zorder=12,
                                    label='Heshang Cave site')
        continue
    ax.scatter(*coord, marker='*', s=34, color=COL_SITES, linewidths=0, zorder=10)
    t, dx, dy, ha = SITE_LABELS[site]
    ax.text(coord[0] + dx, coord[1] + dy, t, fontsize=FS_SITE, ha=ha, va='center', zorder=12)
for core, coord in marine_cores.items():
    ax.scatter(*coord, marker='s', s=16, color=COL_SITES, linewidths=0, zorder=10)
    lab = {'Hole 658C': ('H658C', 1.2, 1.6), 'GeoB9508-5': ('GB9508', 1.2, -1.9)}[core]
    ax.text(coord[0] + lab[1], coord[1] + lab[2], lab[0], fontsize=FS_SITE, ha='left',
            va='center', zorder=12)
ax.scatter(*lake_yoa, marker='o', s=22, color=COL_SITES, linewidths=0, zorder=10)
ax.text(lake_yoa[0], lake_yoa[1] + 2.6, 'Lake Yoa', fontsize=FS_SITE, ha='center',
        va='center', zorder=12)
ax.text(-0.035, 1.07, 'a', transform=ax.transAxes, fontsize=FS_PANEL, fontweight='bold', va='top')

# legend rows beneath the map (marker + key, as in the finished figure)
from matplotlib.lines import Line2D
key_handles = [
    Line2D([], [], marker='*', ls='none', ms=7, color=COL_SITES,
           label='Cave sites: HC = Hulu Cave, TDMC = Tham Doun Mai Cave, SBC = Sanbao Cave, '
                 'JXC = Jiuxian Cave'),
    Line2D([], [], marker='s', ls='none', ms=4, color=COL_SITES,
           label='Marine cores: H658C = Hole 658C, GB9508 = GeoB9508-5'),
    Line2D([], [], marker='o', ls='none', ms=4.5, color=COL_SITES, label='Lake Yoa (lake sediment record)'),
]
fig.legend(handles=key_handles, loc='lower left', bbox_to_anchor=(0.04, 0.0),
           fontsize=FS_TICK, frameon=False, handletextpad=0.3, labelspacing=0.2,
           borderaxespad=0.1)

# ── Panel b ──────────────────────────────────────────────────────────────────
ax_inset = fig.add_axes([0.80, 0.40, 0.14, 0.505])
ng.style_ax_final(ax_inset)
months = np.arange(1, 13)
months_fine = np.linspace(1, 12, 200)

ax2 = ax_inset.twinx()
ng.style_ax_final(ax2)
f_precip = interp1d(months, median_precip.values, kind='linear')
ax2.fill_between(months_fine, 0, f_precip(months_fine), color='steelblue', alpha=0.2,
                 lw=0, zorder=1)
ax2.plot(months, median_precip.values, color='steelblue', lw=0.9, marker='s', ms=2.5,
         zorder=2)

f_dr = interp1d(months, median_dr.values, kind='linear')
ax_inset.plot(months, median_dr.values, color='black', lw=0.8, marker='o', ms=2.5,
              zorder=4)
ax_inset.set_zorder(ax2.get_zorder() + 1); ax_inset.patch.set_visible(False)

assert f_dr(months_fine).max() <= median_dr.values.max() + 1e-9, 'drip interp exceeds observed!'
assert f_precip(months_fine).max() <= median_precip.values.max() + 1e-9, 'precip interp exceeds observed!'
print(f'Panel B check: drip interp max {f_dr(months_fine).max():.2f} <= observed max '
      f'{median_dr.values.max():.2f}; rainfall interp max {f_precip(months_fine).max():.2f} '
      f'<= observed max {median_precip.values.max():.2f}')

ax_inset.set_ylim(0, 26)
ax2.set_ylim(0, 8)
ax_inset.set_xlim(0.5, 12.5)
ax_inset.set_xticks(months)
ax_inset.set_xticklabels(['J', 'F', 'M', 'A', 'M', 'J', 'J', 'A', 'S', 'O', 'N', 'D'], fontsize=FS_TICK)
ax_inset.set_yticks([0, 5, 10, 15, 20, 25])
ax_inset.set_ylabel(r'Drip rate (drips min$^{\mathbf{-1}}$)', color='black', fontsize=FS_LAB,
                    fontweight='bold', labelpad=2)
ax2.set_ylabel('Rainfall (mm/day)', color='steelblue', fontsize=FS_LAB, fontweight='bold',
               labelpad=3)
ax_inset.tick_params(axis='y', colors='black', labelsize=FS_TICK)
ax2.tick_params(axis='y', colors='steelblue', labelsize=FS_TICK)
ax2.spines['right'].set_color('steelblue')
ax_inset.text(-0.42, 1.07, 'b', transform=ax_inset.transAxes, fontsize=FS_PANEL,
              fontweight='bold', va='top')

fig.legend(handles=[modern_line, heshang_handle], loc='lower left',
           bbox_to_anchor=(0.745, 0.03), fontsize=FS_TICK, frameon=False,
           handlelength=1.8, handletextpad=0.4, labelspacing=0.35,
           labels=['Modern summer monsoon\nfringe (Wang et al. 2014)', 'Heshang Cave site'])

for fmt in ('pdf', 'png'):
    fig.savefig(f'{OUT_STEM}.{fmt}', dpi=600)
    print(f'Saved -> {OUT_STEM}.{fmt}')
plt.close(fig)
print('Done.')
