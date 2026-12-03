"""
Orbital-scale coupling of the kinetic-proxy precipitation and HS4 δ¹⁸O to 30°N June
insolation, compared at a common temporal resolution (second revision, Reviewer 2,
comment 3).

Both records are put on the same 20-yr grid over the span of the precipitation
reconstruction (the age grid of the Wang et al. 2018 temperature record), then low-pass
filtered with the same Gaussian kernel before being correlated with insolation. The
Hu et al. (2008) δ¹⁸O spatial-differencing rainfall series is treated the same way.

Inputs (manuscript_figures/HS4_SourceData.xlsx): Fig6_P_recon_dense, Fig6_P_recon_LR,
03_isotopes, 02_chronology, Fig6_Hu, Fig5_insolation.
Outputs: manuscript_figures/output/FigS_insolation_common_filter.{png,pdf},
         manuscript_figures/output/TableS_insolation_common_filter.csv
Note: the workbook must carry cached formula values (open and save it in Excel once).
"""
import os, sys
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'manuscript_figures')
sys.path.insert(0, ROOT); os.chdir(ROOT); os.makedirs('output', exist_ok=True)
import numpy as np, pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy import stats
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import ngeo_style as ng
ng.apply_style(final=True)

F = 'HS4_SourceData.xlsx'
def sh(s, first, cols=None):
    raw = pd.read_excel(F, sheet_name=s, header=None)
    i = raw.index[raw[0].astype(str).str.strip() == first][0]
    d = pd.read_excel(F, sheet_name=s, skiprows=int(i))
    if cols: d = d[cols]
    return d.apply(pd.to_numeric, errors='coerce').dropna()

I   = sh('Fig5_insolation', 'ka_BP')
ins = lambda a: np.interp(a, I.ka_BP, I.Wm2)
LR  = sh('Fig6_P_recon_LR', 'age', ['age', 'P_med'])
DN  = sh('Fig6_P_recon_dense', 'age', ['age', 'P_med'])
ch  = sh('02_chronology', 'depth_cm', ['depth_cm', 'age_yBP'])
iso = sh('03_isotopes', 'depth_cm', ['depth_cm', 'd18O_permil'])
iso['ka'] = np.interp(iso.depth_cm, ch.depth_cm, ch.age_yBP) / 1000.
iso = iso.sort_values('ka')
Hu = sh('Fig6_Hu', 'age_ka', ['age_ka', 'rainfall_mm_yr']).sort_values('age_ka')

lo, hi = LR.age.min() / 1000., LR.age.max() / 1000.
g = np.arange(np.ceil(lo * 50) / 50, hi, 0.02)            # 20-yr grid
series = {'Kinetic-proxy precipitation': np.interp(g, DN.age / 1000., DN.P_med),
          'HS4 δ¹⁸O': np.interp(g, iso.ka, iso.d18O_permil),
          'δ¹⁸O spatial differencing (Hu et al. 2008)': np.interp(g, Hu.age_ka, Hu.rainfall_mm_yr)}
Ig = ins(g)

rows = []
m = (iso.ka >= lo) & (iso.ka <= hi)
rows.append(dict(record='Kinetic-proxy precipitation', filter_yr='none (73 horizons)',
                 r=stats.pearsonr(LR.P_med, ins(LR.age / 1000.))[0], n=len(LR)))
rows.append(dict(record='HS4 δ¹⁸O', filter_yr='none (native samples)',
                 r=stats.pearsonr(iso.d18O_permil[m], ins(iso.ka[m]))[0], n=int(m.sum())))
mh = (Hu.age_ka >= lo) & (Hu.age_ka <= hi)
rows.append(dict(record='δ¹⁸O spatial differencing (Hu et al. 2008)', filter_yr='none (native)',
                 r=stats.pearsonr(Hu.rainfall_mm_yr[mh], ins(Hu.age_ka[mh]))[0], n=int(mh.sum())))
FILTERS = [250, 500, 1000]
filt = {}
for fw in FILTERS:
    for k, v in series.items():
        f = gaussian_filter1d(v, fw / 20., mode='nearest')
        filt[(k, fw)] = f
        rows.append(dict(record=k, filter_yr=f'Gaussian σ = {fw} yr (20-yr grid)',
                         r=np.corrcoef(f, Ig)[0, 1], n=len(g)))
tab = pd.DataFrame(rows); tab['r'] = tab['r'].round(2)
tab.to_csv('output/TableS_insolation_common_filter.csv', index=False)
print(f'span {lo:.3f}-{hi:.3f} ka'); print(tab.to_string(index=False))

# ── figure ──
FW = 500
fig, axs = plt.subplots(1, 2, figsize=(168 / 25.4, 62 / 25.4), gridspec_kw={'width_ratios': [2.1, 1], 'wspace': 0.32})
a = axs[0]; ng.style_ax_final(a)
z = lambda x: (x - x.mean()) / x.std()
P0, O0 = series['Kinetic-proxy precipitation'], -series['HS4 δ¹⁸O']     # δ¹⁸O sign-inverted
Pf, Of = filt[('Kinetic-proxy precipitation', FW)], -filt[('HS4 δ¹⁸O', FW)]
a.plot(g, (P0 - Pf.mean()) / Pf.std(), color=ng.COL_TEAL_300, lw=0.4, alpha=0.6)
a.plot(g, (O0 - Of.mean()) / Of.std(), color=ng.COL_BROWN_200, lw=0.4, alpha=0.6)
a.plot(g, z(Pf), color=ng.COL_TEAL_800, lw=1.3, label=f'Kinetic-proxy precipitation ({FW}-yr filter)')
a.plot(g, z(Of), color=ng.COL_BROWN_500, lw=1.3, label=f'HS4 δ¹⁸O, sign inverted ({FW}-yr filter)')
a.plot(g, z(Ig), color=ng.COL_BG_900, lw=1.0, ls='--', label='30°N June insolation')
a.set_ylim(-3, 4.2)
a.set_xlim(hi, lo); a.set_xlabel('Age (ka BP)'); a.set_ylabel('Standardised value')
a.legend(loc='upper right', fontsize=ng.TEXT_FS, labelspacing=0.2)
a.text(0.015, 0.97, 'a', transform=a.transAxes, fontsize=ng.PANEL_FS, fontweight='bold', va='top')
# panel b: r against filter width
d = axs[1]; ng.style_ax_final(d)
xs = [0] + FILTERS
cols = {'Kinetic-proxy precipitation': ng.COL_TEAL_800, 'HS4 δ¹⁸O': ng.COL_BROWN_500,
        'δ¹⁸O spatial differencing (Hu et al. 2008)': ng.COL_BG_500}
labs = {'Kinetic-proxy precipitation': 'Precipitation', 'HS4 δ¹⁸O': 'δ¹⁸O',
        'δ¹⁸O spatial differencing (Hu et al. 2008)': 'δ¹⁸O differencing'}
for k in series:
    r0 = np.corrcoef(series[k], Ig)[0, 1]
    ys = [abs(r0)] + [abs(np.corrcoef(filt[(k, fw)], Ig)[0, 1]) for fw in FILTERS]
    d.plot(xs, ys, marker='o', ms=3, lw=1.0, color=cols[k], label=labs[k])
d.set_xticks(xs); d.set_xticklabels(['none', '250', '500', '1000'])
d.set_xlabel('Gaussian filter σ (yr)'); d.set_ylabel('|r| with insolation')
d.set_ylim(0, 1.05); d.legend(loc='center right', fontsize=ng.TEXT_FS)
d.text(0.04, 0.97, 'b', transform=d.transAxes, fontsize=ng.PANEL_FS, fontweight='bold', va='top')
for fmt in ('png', 'pdf'):
    fig.savefig(f'output/FigS_insolation_common_filter.{fmt}', dpi=600, bbox_inches='tight')
print('saved output/FigS_insolation_common_filter.png/pdf')
