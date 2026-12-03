#!/usr/bin/env python3
"""
events_differ_pcp.py -- reproduces the numbers in Supplementary Methods 13.2
(prior-calcite-precipitation signature at 8.2 ka and its absence at 5.2 ka) from released data.

Inputs
  manuscript_figures/HS4_SourceData.xlsx
      07_PCP_8p2ka   carbonate-digest Mg, Sr and Ca across 230.8-236.3 cm (n = 47)
      03_isotopes, 02_chronology
  manuscript_figures/external/HS4_TE_multielement.csv   whole-record V (589 samples)

Definitions
  8.2 ka interval  = 230.8-236.8 cm
  5.2 ka core      = 155.2-157.8 cm (as in Supplementary Methods 12)
  whole-record contrasts: median in window / median of all other samples, Mann-Whitney U
  isotope contrasts: window mean minus mean of a +/-0.5 ka flanking baseline, Mann-Whitney U
"""
import os
import numpy as np, pandas as pd
from scipy.stats import spearmanr, mannwhitneyu
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
EXT = os.path.join(ROOT, 'manuscript_figures', 'external'); WB = os.path.join(ROOT, 'manuscript_figures', 'HS4_SourceData.xlsx')
W82 = (230.8, 236.8); W52 = (155.2, 157.8)

b = pd.read_excel(WB, sheet_name='07_PCP_8p2ka', header=3)
b = b[b['depth_cm'].notna()]
b['MgCa'] = b.Mg_ppb / b.Ca_ppb; b['SrCa'] = b.Sr_ppb / b.Ca_ppb
r, p = spearmanr(b.MgCa, b.SrCa)
print(f"8.2 ka digest: n = {len(b)}, {b.depth_cm.min():.1f}-{b.depth_cm.max():.1f} cm")
print(f"  rho(Mg/Ca, Sr/Ca) = {r:+.2f}  p = {p:.2g}")

te = pd.read_csv(os.path.join(EXT, 'HS4_TE_multielement.csv'))
def contrast(col, lo, hi):
    m = (te.depth_cm >= lo) & (te.depth_cm <= hi); a = te[m][col].dropna(); o = te[~m][col].dropna()
    return a.median() / o.median(), mannwhitneyu(a, o)[1], len(a)
print("\nV, window median / rest-of-record median (Mann-Whitney):")
for lab, w in (('8.2 ka', W82), ('5.2 ka', W52)):
    f, p, n = contrast('V', *w); print(f"  {lab}: x{f:.2f}  p = {p:.2g}  n = {n}")

iso = pd.read_excel(WB, sheet_name='03_isotopes', header=4).apply(pd.to_numeric, errors='coerce').dropna(subset=['depth_cm'])
ch = pd.read_excel(WB, sheet_name='02_chronology', header=6)[['depth_cm', 'age_yBP']].apply(pd.to_numeric, errors='coerce').dropna().sort_values('depth_cm')
iso['age'] = np.interp(iso.depth_cm, ch.depth_cm, ch.age_yBP)
print("\nIsotope contrasts (window mean - +/-0.5 ka flanking mean, Mann-Whitney):")
for lab, (lo, hi) in (('8.2 ka', W82), ('5.2 ka', W52)):
    ev = iso[(iso.depth_cm >= lo) & (iso.depth_cm <= hi)]; alo, ahi = ev.age.min(), ev.age.max()
    fl = iso[((iso.age >= alo - 500) & (iso.age < alo)) | ((iso.age > ahi) & (iso.age <= ahi + 500))]
    for col, name in (('d13C_permil', 'd13C'), ('d18O_permil', 'd18O')):
        print(f"  {lab} {name}: {ev[col].mean()-fl[col].mean():+.2f} permil  p = {mannwhitneyu(ev[col], fl[col])[1]:.2g}  (n = {len(ev)} vs {len(fl)})")
