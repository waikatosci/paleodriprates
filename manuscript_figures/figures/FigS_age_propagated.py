"""
Supplementary Figure — effect of chronological uncertainty on the drip-rate and δ¹⁸O records.

Added in the second revision (Reviewer 1, comment 2): the age-propagated envelopes that
were overlaid on Fig. 5 are shown here instead, beside the best-estimate (native-chronology)
records that Fig. 5 now carries alone.

Reads from HS4_SourceData.xlsx:
  02_chronology          age model (depth -> age)
  04_driprate_posterior  1 cm drip-rate percentiles (best-estimate chronology)
  Fig5_driprate_AP       age-propagated drip-rate median and IQR (1,000 age-model realisations)
  03_isotopes            δ¹⁸O on depth
  Fig5_d18O_AP           δ¹⁸O age-propagated IQR
"""
import os as _os, sys as _sys
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _ROOT); _os.chdir(_ROOT); _os.makedirs('output', exist_ok=True)

import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import ticker, gridspec
import ngeo_style as ng
ng.apply_style(final=True)

SOURCE = 'HS4_SourceData.xlsx'
OUT_STEM = 'output/FigS_age_propagated'


def _sheet(name, first_col):
    raw = pd.read_excel(SOURCE, sheet_name=name, header=None)
    hit = raw.index[raw[0].astype(str).str.strip() == first_col][0]
    return pd.read_excel(SOURCE, sheet_name=name, skiprows=int(hit)).dropna(how='all')


chron = _sheet('02_chronology', 'depth_cm')
chron = chron[pd.to_numeric(chron['age_yBP'], errors='coerce').notna()]
d2a = lambda d: np.interp(d, chron['depth_cm'].astype(float), chron['age_yBP'].astype(float)) / 1000.

lr = _sheet('04_driprate_posterior', 'depth').apply(pd.to_numeric, errors='coerce').dropna()
lr['ka'] = d2a(lr['depth'].values)
ap = _sheet('Fig5_driprate_AP', 'age_calBP').apply(pd.to_numeric, errors='coerce').dropna()
ap['ka'] = ap['age_calBP'] / 1000.
iso = _sheet('03_isotopes', 'depth_cm')[['depth_cm', 'd18O_permil']].apply(pd.to_numeric, errors='coerce').dropna()
iso['ka'] = d2a(iso['depth_cm'].values)
iso = iso.sort_values('ka')
iap = _sheet('Fig5_d18O_AP', 'age_ka').apply(pd.to_numeric, errors='coerce').dropna().sort_values('age_ka')
print(f'[source] 1 cm: {len(lr)}, AP drip: {len(ap)}, δ18O: {len(iso)}, AP δ18O: {len(iap)}')

COL_BE, COL_BE_F = ng.COL_TEAL_800, ng.COL_TEAL_200   # best-estimate (blue)
COL_AP, COL_AP_F = ng.COL_BG_700, ng.COL_BG_200       # age-propagated (charcoal/grey)
EVENTS = {k: {**v, 'c': v['c'] / 1000., 'hw': v['hw'] / 1000.} for k, v in ng.EVENTS_FIG5.items()}

fig = plt.figure(figsize=(168.2 / 25.4, 110 / 25.4))
gs = gridspec.GridSpec(2, 1, figure=fig, hspace=0.05, height_ratios=[3, 2],
                       left=0.08, right=0.985, top=0.98, bottom=0.1)
ax = fig.add_subplot(gs[0]); bx = fig.add_subplot(gs[1], sharex=ax)
for a in (ax, bx):
    ng.style_ax_final(a)
    for ev in EVENTS.values():
        a.axvspan(ev['c'] - ev['hw'], ev['c'] + ev['hw'], color=ev['col'], alpha=0.35, lw=0, zorder=0.5)

# a — drip rate
ax.fill_between(lr['ka'], lr['pc25'], lr['pc75'], color=COL_BE_F, alpha=0.8, lw=0, zorder=2,
                label='Best-estimate IQR')
ax.plot(lr['ka'], lr['pc50'], color=COL_BE, lw=0.8, zorder=4, label='Best-estimate median')
ax.fill_between(ap['ka'], ap['DR_pc25'], ap['DR_pc75'], color=COL_AP_F, alpha=0.55, lw=0, zorder=3,
                label='Age-propagated IQR')
ax.plot(ap['ka'], ap['DR_med'], color=COL_AP, lw=0.8, zorder=5, label='Age-propagated median')
ax.set_ylim(0, 45); ax.yaxis.set_major_locator(ticker.MultipleLocator(10))
ax.set_ylabel(r'Drip rate (drips min$^{\mathbf{-1}}$)')
ax.legend(loc='lower right', fontsize=ng.TEXT_FS, labelspacing=0.25, ncol=2, columnspacing=1.2)
for k, t in [('8.2 ka', '8.2\nka'), ('5.2 ka', '5.2\nka')]:
    ng.event_label(ax, EVENTS[k]['c'], t, y=0.975)
ax.text(0.01, 0.975, 'a', transform=ax.transAxes, fontsize=ng.PANEL_FS, fontweight='bold', va='top')
plt.setp(ax.get_xticklabels(), visible=False)

# b — δ18O
bx.fill_between(iap['age_ka'], iap['pc25'], iap['pc75'], color=COL_AP_F, alpha=0.7, lw=0, zorder=2,
                label='Age-propagated IQR')
bx.plot(iso['ka'], iso['d18O_permil'], color=ng.COL_BG_900, lw=0.6, zorder=4,
        label='Best-estimate chronology')
bx.set_ylim(iso['d18O_permil'].quantile(0.995) + 0.3, iso['d18O_permil'].quantile(0.005) - 0.3)
bx.yaxis.set_major_locator(ticker.MultipleLocator(1))
bx.set_ylabel(r'δ$^{\mathbf{18}}$O (‰ VPDB)')
bx.legend(loc='upper right', fontsize=ng.TEXT_FS, labelspacing=0.25, ncol=2, columnspacing=1.2)
bx.text(0.01, 0.955, 'b', transform=bx.transAxes, fontsize=ng.PANEL_FS, fontweight='bold', va='top')
bx.set_xlim(9.6, -0.06); bx.set_xlabel('Age (ka BP)')
bx.xaxis.set_major_locator(ticker.MultipleLocator(1)); bx.xaxis.set_minor_locator(ticker.MultipleLocator(0.5))

for fmt in ('pdf', 'png'):
    fig.savefig(f'{OUT_STEM}.{fmt}', dpi=600, bbox_inches='tight')
    print(f'Saved -> {OUT_STEM}.{fmt}')
