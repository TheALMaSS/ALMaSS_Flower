#!/usr/bin/env python3
"""Figures of the preprint "The ALMaSS flower resource model (v1.0)": Figs. 1-6 as vector PDF (text kept as text,
TrueType fonts embedded) and 300 dpi PNG previews.

Fig. 1 data flow and provenance (drawn); Fig. 2 from species to field (results fig2/); Fig. 3 phenology accuracy (the
phenology model tables) and the Danish check (results timing/); Fig. 4 example landscapes (r1_summary/); Fig. 5
habitat supply of all Danish landscapes (national/national_habitat.csv); Fig. 6 daily supply in the component
scenarios S1-S4 (flw/flw_daily.csv).
Paths from config.yaml: results_dir, phenology_tables_dir (Fig. 3 also reads
end_fallback_params.csv and frc_dk_termination.csv there), output_dir (figures go to <output_dir>/preprint/figures).
Usage: make_figures.py
"""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'analysis'))      # r1_summarise
try:
    from almass_flower import config
except ImportError:                                   # run from a checkout without installing the package
    sys.path.insert(0, str(HERE.parents[2]))
    from almass_flower import config

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import PatchCollection
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

R = str(config.require('results_dir'))
PT = str(config.require('phenology_tables_dir'))
OUT = os.path.join(str(config.require('output_dir')), 'preprint', 'figures')
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({'font.size': 9, 'axes.titlesize': 9, 'axes.labelsize': 9, 'legend.fontsize': 8,
                     'font.family': 'DejaVu Sans',
                     'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none'})   # text stays text


def label(ax, s):
    ax.text(-0.12, 1.04, s, transform=ax.transAxes, fontsize=11, fontweight='bold', va='bottom')


def save(fig, name, **kw):
    """Vector PDF for the manuscript and a PNG preview, same layout."""
    kw.setdefault('bbox_inches', None)
    fig.savefig(os.path.join(OUT, name + '.pdf'), **kw)
    fig.savefig(os.path.join(OUT, name + '.png'), dpi=300, **kw)


# ---------------- Fig. 1: data flow and provenance ----------------
fig, ax = plt.subplots(figsize=(7.2, 5.4))
ax.set_xlim(0, 100)
ax.set_ylim(-3, 79)
ax.axis('off')
C = {'obs': '#dbe9f6', 'model': '#e5f2dc', 'gen': '#fdf0d5', 'alm': '#f2dede'}


def box(x, y, w, h, text, c, tag=None, other=False):
    """Solid outline: this work; dashed outline: from other work (tag names whose)."""
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.4', fc=c, ec='0.25', lw=0.9,
                                linestyle=(0, (3, 2)) if other else '-'))
    if tag:
        ax.text(x + w / 2, y + h * 0.64, text, ha='center', va='center', fontsize=6.2, linespacing=1.2)
        ax.text(x + w / 2, y + h * 0.16, tag, ha='center', va='center', fontsize=5.4, style='italic', color='0.3',
                linespacing=1.1)
    else:
        ax.text(x + w / 2, y + h / 2, text, ha='center', va='center', fontsize=6.2, linespacing=1.2)


def arrow(x1, y1, x2, y2, ls='-'):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle='-|>', mutation_scale=8, lw=0.8, color='0.25',
                                 linestyle=ls, shrinkA=0, shrinkB=0))


for y, h in ((71, 'Data'), (50.5, 'Species and\ncrop inputs'), (29.5, 'Resource\ngeneration'), (9.5, 'ALMaSS')):
    ax.text(0, y, h, fontsize=7.5, fontweight='bold', va='center')
# data
R1, H1 = 66, 10
X1, W1 = (15, 36.5, 58, 79.5), 19.5
box(X1[0], R1, W1, H1, 'FRC flowering records:\n5.47 M starts, 363 000\nstart-end site-years', C['obs'],
    tag='Ziółkowska et al., 2026', other=True)
box(X1[1], R1, W1, H1, 'ERA5-Land weather:\nobservation sites and\n653 Danish landscapes', C['obs'], other=True)
box(X1[2], R1, W1, H1, 'Danish iNaturalist\nflowering records', C['obs'], other=True)
box(X1[3], R1, W1, H1, 'C2D2 crop phenology:\n72 026 BBCH records', C['obs'], other=True)
# species and crop inputs
R2, H2 = 42, 16
W2 = 15.4
X2 = [15 + i * (W2 + 1.75) for i in range(5)]
box(X2[0], R2, W2, H2, 'Flowering start\nand end models,\n225 species', C['model'],
    tag='builds on FRC degree-\nday models; elastic net\nand LSTM: E. Fini')
box(X2[1], R2, W2, H2, 'Habitat\ncompositions,\n99 curves', C['model'],
    tag='FRC habitats adapted;\nDanish curves added')
box(X2[2], R2, W2, H2, 'Nectar, sugar,\npollen per floral\nunit; flower\nlongevity', C['model'],
    tag='FRC; Filipiak et al.\n(2022)', other=True)
box(X2[3], R2, W2, H2, 'Pollen preference\nscores per bee', C['model'], tag='N. Capela, Better-B', other=True)
box(X2[4], R2, W2, H2, 'Crop flower\ncurves; degree-\ndays at BBCH\n60, 65, 69', C['model'])
# resource generation
R3, H3 = 24, 11
box(15, R3, 52, H3, 'Habitat table generator (Python, before the simulation):\ncurve × day for 10 weather years per landscape;\n'
    'nectar, sugar, pollen, open flowers, pollen quality per bee', C['gen'])
box(70, R3, 29, H3, 'Crop flowering in ALMaSS\n(C++, during the simulation):\nBBCH timing, changed by\nsowing, cutting, grazing, harvest',
    C['gen'])
# ALMaSS
R4, H4 = 4, 11
box(15, R4, 41, H4, 'Pollen and nectar per m$^2$ for every\npolygon and day', C['alm'],
    tag='module concept and first code: C. J. Topping;\nrewritten here')
box(62, R4, 37, H4, 'ALMaSS landscape (1 m polygons),\nfarms and crop management,\nbee models', C['alm'],
    tag='C. J. Topping et al.', other=True)
g = 0.6   # gap between arrow tips and boxes (boxes have 0.4 padding)
# data -> inputs
arrow(X1[0] + W1 / 2, R1 - g, X2[0] + W2 / 2, R2 + H2 + g)
arrow(X1[1] + 3, R1 - g, X2[0] + W2 - 2, R2 + H2 + g)
arrow(X1[2] + 2, R1 - g, X2[0] + W2 + 0.2, R2 + H2 - 2)
ax.text(59.5, 61.6, 'check; window corrections', fontsize=6, style='italic', color='0.3')
arrow(X1[3] + W1 / 2 + 2, R1 - g, X2[4] + W2 / 2, R2 + H2 + g)
# inputs -> generation
for i in range(4):
    arrow(X2[i] + W2 / 2, R2 - g, 15 + 52 * (i + 0.5) / 4, R3 + H3 + g)
arrow(X2[4] + W2 / 2, R2 - g, X2[4] + W2 / 2, R3 + H3 + g)
# generation -> ALMaSS
arrow(35.5, R3 - g, 35.5, R4 + H4 + g)
arrow(76, R3 - g, 50, R4 + H4 + g)
arrow(91, R4 + H4 + g, 91, R3 - g)
ax.text(92, 19.6, 'management\nevents', fontsize=5.6, style='italic', color='0.3', va='center')
arrow(56.6, R4 + H4 / 2, 61.4, R4 + H4 / 2)
# legend
ax.add_patch(FancyBboxPatch((15, -2.2), 4, 1.8, boxstyle='round,pad=0.2', fc='white', ec='0.25', lw=0.9))
ax.text(20.5, -1.3, 'this work', fontsize=6.2, va='center')
ax.add_patch(FancyBboxPatch((33, -2.2), 4, 1.8, boxstyle='round,pad=0.2', fc='white', ec='0.25', lw=0.9,
                            linestyle=(0, (3, 2))))
ax.text(38.5, -1.3, 'from other work (Tables 2, 3)', fontsize=6.2, va='center')
save(fig, 'Fig1_data_flow', bbox_inches='tight')
plt.close(fig)

# ---------------- Fig. 2: from species to field ----------------
F2 = os.path.join(R, 'fig2')
d = pd.read_csv(os.path.join(F2, 'species_curve.csv'))
f = pd.read_csv(os.path.join(F2, 'fields.csv'))
e = pd.read_csv(os.path.join(F2, 'events.csv'))
# panel (c): a cut set-aside field on the fallow curve 75; panel (d): a grazed conventional ley on curve 42
ch = pd.read_csv(os.path.join(F2, 'fields_chosen.csv')).set_index('role').PolyID
PANELS = ((int(ch['cut']), f'Set-aside cut for hay (field {int(ch["cut"])})', 'cut', 'c', 'curve75_sugar'),
          (int(ch['grazed']), f'Grazed ley (field {int(ch["grazed"])})', 'cattle_out', 'd', 'curve42_sugar'))
fig, ax = plt.subplots(2, 2, figsize=(7.2, 5.2), sharex=True)
a = ax[0, 0]
a.plot(d.doy, d.Trifolium_repens_sugar_m2, label='white clover')
a.plot(d.doy, d.Trifolium_pratense_sugar_m2, label='red clover')
a.set_ylabel('Sugar (mg m$^{-2}$ d$^{-1}$)')
a.set_title('Species in a clover-grass ley (2021 weather)')
a.legend(frameon=False)
label(a, 'a')
a = ax[0, 1]
a.plot(d.doy, d.curve42_sugar, 'k', label='sugar')
a.plot(d.doy, d.curve42_pollen, color='tab:orange', label='pollen')
a.set_ylabel('mg m$^{-2}$ d$^{-1}$')
a.set_title('Habitat curve 42 (clover-grass), uncut')
a.legend(frameon=False)
label(a, 'b')
for a, (pid, title, ev, lab, ref) in zip((ax[1, 0], ax[1, 1]), PANELS):
    g = f[f.PolyID == pid].groupby('Day').Sugar.sum().reindex(range(365), fill_value=0.0)
    a.plot(d.doy, d[ref], color='0.75', lw=0.8, label='uncut curve')
    a.plot(g.index + 1, g.values, 'k', label='field')
    days = e[(e['Parcel No'] == pid) & (e['FarmToDo'].str.startswith(ev))]['Day'].values
    for dd in days:
        a.axvline(dd + 1, color='tab:red' if ev.startswith('cut') else 'tab:green', lw=0.6, alpha=0.7)
    a.set_title(title)
    a.set_xlabel('Day of year')
    a.set_ylabel('Sugar (mg m$^{-2}$ d$^{-1}$)')
    a.legend(frameon=False, loc='upper left')   # both panels have free space at upper left (field curves peak late)
    label(a, lab)
ax[1, 0].set_xlim(90, 300)
fig.tight_layout()
save(fig, 'Fig2_species_to_field')
plt.close(fig)

# ---------------- Fig. 3: phenology accuracy and Danish check ----------------
s = pd.read_csv(os.path.join(PT, 'start_species_table.csv'))
en = pd.read_csv(os.path.join(PT, 'end_species_table.csv'))
sb = pd.read_csv(os.path.join(PT, 'start_best_models.csv'))
eb = pd.read_csv(os.path.join(PT, 'end_best_models.csv'))
TD = os.path.join(R, 'timing')
tk = pd.read_csv(os.path.join(TD, 'timing_dk300.csv'))
tn = pd.read_csv(os.path.join(TD, 'timing_national.csv'), index_col=0)
fig, ax = plt.subplots(2, 3, figsize=(7.2, 5.8))
a = ax[0, 0]
sm = {'Thermal': 'mae_thermal', 'Climate': 'mae_climate', 'Elastic net': 'mae_elastic_net', 'LSTM': 'mae_lstm_mb64'}
data = [s[c].dropna() for c in sm.values()] + [sb.frc_mae.dropna(), sb.mae.dropna()]
a.boxplot(data, showfliers=False, widths=0.6)
a.set_xticks(range(1, 7))
a.set_xticklabels(list(sm.keys()) + ['FRC', 'Best'], fontsize=7, rotation=45, ha='right')
a.set_ylabel('Start MAE (d)')
a.set_title(f'Start, {sb.shape[0]} species')
label(a, 'a')
a = ax[0, 1]
emap = {'Thermal floor': 'mae_thermal_floor', 'Climate': 'mae_climate', 'Elastic net': 'mae_elastic_net',
        'LSTM': 'mae_lstm_mb64', 'Bounded': 'mae_bounded'}
data = [en[c].dropna() for c in emap.values()] + [eb.frc_mae.dropna(), eb.mae.dropna(), eb.end_mae_predstart.dropna()]
a.boxplot(data, showfliers=False, widths=0.6)
a.set_xticks(range(1, 9))
a.set_xticklabels(list(emap.keys()) + ['FRC', 'Best', 'Best, pred. start'], fontsize=7, rotation=45, ha='right')
a.set_ylabel('End MAE (d)')
a.set_title(f'End, {eb.shape[0]} species')
label(a, 'b')
a = ax[0, 2]
# data-poor species with an FRC end model: share of Danish start years (DK_ID300 weather) in which the end falls
# after 31 Dec or never, FRC thermal time vs the deployed thermal floor (phenology step 11)
term = pd.read_csv(os.path.join(PT, 'end_fallback_params.csv')).merge(
    pd.read_csv(os.path.join(PT, 'frc_dk_termination.csv')), on='species_id', how='left')
term = term[term.frc_dk_past_dec31.notna()]
bars = [(100 * term[c].mean(), int((term[c] > 0).sum())) for c in ('frc_dk_past_dec31', 'dk_past_dec31')]
a.bar([0, 1], [v for v, _ in bars], color=['tab:gray', 'tab:green'])
a.set_xticks([0, 1])
a.set_xticklabels(['FRC thermal\ntime', 'Thermal\nfloor'], fontsize=7.5)
a.set_ylim(0, 36)
a.set_ylabel('Site-years not ending (%)')
a.set_title(f'End termination, {len(term)}\ndata-poor species')
for x, (v, n) in enumerate(bars):
    a.text(x, v + 0.8, f'{n} species', ha='center', fontsize=7)
label(a, 'c')
for a, xc, yc, ttl, lab in ((ax[1, 0], 'p10', 'start', 'Start vs iNat. p10', 'd'),
                            (ax[1, 1], 'p90', 'end', 'End vs iNat. p90', 'e')):
    a.scatter(tk[xc], tk[yc], s=9)
    lo, hi = 60, 330
    a.plot([lo, hi], [lo, hi], 'k--', lw=0.7)
    a.set_xlim(lo, hi)
    a.set_ylim(lo, hi)
    a.set_xlabel(f'iNaturalist {xc} (day of year)')
    a.set_ylabel(f'Model {yc} (day of year)')
    a.set_title(f'{ttl}, {len(tk)} spp.')
    label(a, lab)
a = ax[1, 2]
a.scatter(tn.Lat, tn.StartDeviation_d, s=4)
a.set_xlabel('Latitude (°N)')
a.set_ylabel('Start vs national mean (d)')
a.set_title('653 Danish landscapes')
label(a, 'f')
fig.tight_layout()
save(fig, 'Fig3_phenology_accuracy')
plt.close(fig)


# ---------------- Fig. 4: example landscapes, drawn from r1_summary ----------------
from r1_summarise import ORDER
cmap = plt.get_cmap('tab20')
colours = {s: cmap(i % 20) for i, s in enumerate(ORDER)}
prof = pd.read_csv(os.path.join(R, 'r1_summary', 'daily_profile.csv'))
rngd = pd.read_csv(os.path.join(R, 'r1_summary', 'daily_total_range.csv'))
ex = [('DK_ID300', 'mixed (reference)'), ('DK_ID479', 'arable, Lolland'),
      ('DK_ID018', 'dairy, W Jutland'), ('DK_ID296', 'semi-natural'),
      ('DK_ID648', 'Bornholm')]
fig, ax = plt.subplots(5, 2, figsize=(7.2, 9.2), sharex=True)
used = []
for i, (ls, desc) in enumerate(ex):
    for j, v in enumerate(['Sugar', 'Pollen']):
        a = ax[i, j]
        w = prof[prof.Landscape == ls].pivot(index='Day', columns='Source', values=v).fillna(0.0)
        w = w.reindex(range(365), fill_value=0.0)
        srcs = [s for s in ORDER if s in w.columns and w[s].sum() > 0]
        used += [s for s in srcs if s not in used]
        a.stackplot(w.index + 1, [w[s] for s in srcs], colors=[colours[s] for s in srcs], linewidth=0)
        r = rngd[rngd.Landscape == ls]
        a.plot(r.Day + 1, r[f'{v}_p10'], 'k:', lw=0.6)
        a.plot(r.Day + 1, r[f'{v}_p90'], 'k:', lw=0.6)
        a.set_xlim(60, 300)
        a.set_ylim(0, None)
        a.tick_params(labelsize=7)
        if i == 0:
            a.set_title(f'{v} (mg m$^{{-2}}$ land d$^{{-1}}$)')
        if j == 0:
            a.set_ylabel(f'{ls}\n{desc}', fontsize=7)
            a.yaxis.set_label_coords(-0.16, 0.45)
        label(a, 'abcdefghij'[2 * i + j])
for a in ax[-1]:
    a.set_xlabel('Day of year')
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
hs = [Patch(fc=colours[s], label=s) for s in ORDER if s in used] + \
     [Line2D([], [], color='k', ls=':', lw=0.8, label='10th/90th percentile of total')]
fig.legend(handles=hs, loc='lower center', ncol=4, fontsize=7, frameon=False)
fig.tight_layout(rect=(0, 0.085, 1, 1))
save(fig, 'Fig4_example_landscapes')
plt.close(fig)

# ---------------- Fig. 5: habitat supply of all Danish landscapes ----------------
nh = pd.read_csv(os.path.join(R, 'national', 'national_habitat.csv'))
fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.3))
TILE = 10.0                                          # landscapes are 10 x 10 km squares; Lat, Lon = centre
for k, (ax, col, lab, cm) in enumerate(((axes[0], 'HabitatSugar_g_m2', 'Habitat sugar\n(g m$^{-2}$ land yr$^{-1}$)', 'YlGn'),
                                        (axes[1], 'HabitatPollen_g_m2', 'Habitat pollen\n(g m$^{-2}$ land yr$^{-1}$)', 'YlOrBr'),
                                        (axes[2], 'AprJunShareSugar', 'Share of habitat sugar\nin April-June', 'PuBu'))):
    v = nh[col].quantile([0.02, 0.98])   # small coastal tiles (little land) would otherwise set the scale
    dlat = TILE / 111.2
    sq = [Rectangle((r.Lon - dlat / np.cos(np.radians(r.Lat)) / 2, r.Lat - dlat / 2), dlat / np.cos(np.radians(r.Lat)),
                    dlat) for r in nh.itertuples()]
    pc = PatchCollection(sq, cmap=cm, linewidths=0, edgecolor='none')
    pc.set_array(nh[col].values)
    pc.set_clim(v.iloc[0], v.iloc[1])
    ax.add_collection(pc)
    small = nh.LandArea_km2 < 50                  # outlined: less than 50 km2 of land
    ax.add_collection(PatchCollection([s for s, m in zip(sq, small) if m], facecolor='none', edgecolor='0.3',
                                      linewidths=0.3))
    ax.set_xlim(nh.Lon.min() - 0.1, nh.Lon.max() + 0.1)
    ax.set_ylim(nh.Lat.min() - 0.06, nh.Lat.max() + 0.06)
    ax.set_aspect(1 / np.cos(np.radians(56)))
    ax.set_title(lab, fontsize=8)
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(pc, ax=ax, orientation='horizontal', fraction=0.06, pad=0.03, shrink=0.9, extend='both')
    cb.ax.tick_params(labelsize=7)
    cb.solids.set_rasterized(False)               # keep the colour bar vector
    ax.text(0.0, 1.0, 'abc'[k], transform=ax.transAxes, fontsize=11, fontweight='bold', va='bottom')
fig.tight_layout(w_pad=0.5)
save(fig, 'Fig5_national_habitat', bbox_inches='tight')
plt.close(fig)

# ---------------- Fig. 6: daily supply in the component scenarios ----------------
fd = pd.read_csv(os.path.join(R, 'flw', 'flw_daily.csv'))
sn = {'S1': ('S1 full model', 'k', 1.4), 'S2': ('S2 one DD rule', 'tab:blue', 0.9),
      'S3': ('S3 crop DD windows', 'tab:red', 0.9), 'S4': ('S4 no cut/graze', 'tab:green', 0.9)}
fig, r0 = plt.subplots(1, 2, figsize=(7.2, 2.9))
for k, (v, lab) in enumerate((('Sugar', 'a'), ('Pollen', 'b'))):
    a = r0[k]
    a.axvspan(91, 181, color='0.92', lw=0)
    for sc, (nm, colr, lw) in sn.items():
        x = fd[fd.Scenario == sc]
        a.plot(x.Day + 1, x[v], color=colr, lw=lw, label=nm)
    a.set_xlim(60, 300)
    a.set_xlabel('Day of year')
    a.set_ylabel(f'{v} (mg m$^{{-2}}$ land d$^{{-1}}$)')
    a.set_ylim(0, fd[v].max() * 1.45)           # headroom: the legend must not cover the S3 peaks
    if k == 1:
        a.legend(fontsize=6.5, frameon=False, loc='upper center', ncol=2, handlelength=1.5, columnspacing=1.0)
    label(a, lab)
fig.tight_layout()
save(fig, 'Fig6_components_supply')
plt.close(fig)
print(sorted(os.listdir(OUT)))
