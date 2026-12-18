#!/usr/bin/env python3
"""
Step 12: garden (curve 34) and urban park (curve 35) compositions from the Baldock et al. 2019 floral counts and the
Tew et al. 2021 nectar sugar per floral unit (Dryad, CC0).

Method of Tew et al. 2021: dated floral-unit counts per site (Baldock et al. 2019: 4 UK cities, 40 garden and 40 park
sites, 3 visits April-September) x sugar per floral unit per 24 h / 75 m2 (25 m2 of quadrats x 3 visits) x 183 days.
The step first reproduces Tew's site sugar (printed check), then per taxon and land use:
  * annual sugar per m2 = mean over the 40 sites; mean standing floral units per m2;
  * flowering months = months in which the taxon is detected in at least 25 % of the maximum monthly detection rate
    over all 360 sites' visits;
  * taxa that are FRC species with a phenology model and FRC sugar ('FRC'): floral units = annual sugar / FRC sugar
    per floral unit, FRC pollen;
  * all other taxa ('pseudo'): a named pseudo-species with Tew's sugar per floral-unit-day, floral units = standing
    floral units per m2 x 183; phenology carrier = own species, else the congener with the best overlap (>= 50 %)
    between its reference window (step 11) and the taxon's flowering months, else the same family (>= 50 %), else
    the best overlap of any modelled species; pollen = sugar x pollen:sugar ratio (own FRC species or genus median
    if inside the FRC inter-quartile range, else the FRC median).
Step 13 turns this into curves 34 and 35 and adds the pseudo-species to the production table.

Inputs (config keys): tew_baldock_dir (Floral_abundance.xlsx, Nectar_sugar_per_taxon.xlsx,
    Site-level_Q2_Nine_land_uses.xlsx), frc_dir; work_dir/habitats/reference_windows.csv (step 11);
    the list of phenology models of the repository
Outputs (work_dir/habitats): garden_park_taxa.csv (one row per taxon), garden_park_comp.json (per land use the list
    of taxa with kind, FRC species id, floral units, sugar, pollen, phenology carrier)

Usage
    python build/habitats/12_garden_park.py
"""
import collections
import csv
import json
import re
import statistics

import openpyxl

from almass_flower import config
from almass_flower.generator import PHENOLOGY_PROXY as PROXY

LU = {'Garden': 34, 'Park': 35}
ALIAS = {'Taraxacum agg': 'Taraxacum officinale', 'Rubus fruticosus agg': 'Rubus fruticosus',
         'Ribes nigrum and hybrids': 'Ribes nigrum', 'Silene dioica/latifolia and hybrid': 'Silene dioica'}
MDOY = [0, 1, 32, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335, 366]


def main():
    SRC = config.require('tew_baldock_dir')
    FRC_IN = config.require('frc_dir')
    W = config.require('work_dir') / 'habitats'

    wb = openpyxl.load_workbook(SRC / 'Nectar_sugar_per_taxon.xlsx', read_only=True)
    rows = list(wb['Sugar_values'].iter_rows(values_only=True))
    H = rows[0]
    TAX = {r[0]: dict(zip(H, r)) for r in rows[1:] if r[0]}
    SUG = {t: float(d['sugar_per_floral_unit_ug']) for t, d in TAX.items()}

    wb = openpyxl.load_workbook(SRC / 'Floral_abundance.xlsx', read_only=True)
    cnt = []                                          # (lu, site, date, taxon, fu)
    for r in list(wb['Q2_Nine_land_uses'].iter_rows(values_only=True))[1:]:
        if r[0] and r[2] in LU:
            cnt.append((r[2], f'{r[0]} {r[1]}', r[3], r[4], float(r[5])))
    missing = sorted({c[3] for c in cnt if c[3] not in SUG})
    print('taxa without sugar value:', missing)

    # ---- check: Tew's site sugar
    site_sug = collections.defaultdict(float)
    for lu, s, d, t, fu in cnt:
        site_sug[(lu, s)] += fu * SUG.get(t, 0.0)
    wb = openpyxl.load_workbook(SRC / 'Site-level_Q2_Nine_land_uses.xlsx', read_only=True)
    ref = {(r[3], r[1]): float(r[4]) for r in list(wb['All_plants'].iter_rows(values_only=True))[1:] if r[3] in LU}
    dev = [abs(site_sug[k] - v) / max(v, 1) for k, v in ref.items()]
    print(f'reproduction of Tew site sugar: {len(ref)} sites, max rel. deviation {max(dev):.2e}')
    for lu in LU:
        v = [site_sug.get(k, 0.0) / 75 for k in ref if k[0] == lu]
        print(f'{lu}: sites {len(v)}  daily sugar ug/m2: median {statistics.median(v):,.0f}  mean '
              f'{statistics.mean(v):,.0f}  -> per year (x183 d, mean) {statistics.mean(v) * 183 / 1e6:.2f} g')

    # ---- per-taxon annual sugar (mean over the 40 sites), observed months, FRC match
    nsite = {lu: len([k for k in ref if k[0] == lu]) for lu in LU}
    ann = {lu: collections.defaultdict(float) for lu in LU}        # ug sugar m-2 yr-1 (x183 d)
    fu_m2 = {lu: collections.defaultdict(float) for lu in LU}      # mean standing floral units m-2
    months = collections.defaultdict(lambda: collections.Counter())
    for lu, s, d, t, fu in cnt:
        ann[lu][t] += fu * SUG[t] / 75 * 183 / nsite[lu]
        fu_m2[lu][t] += fu / 75 / nsite[lu]
        months[t][d.month] += fu * max(SUG[t], 1e-3)
    FRC = {}
    for r in csv.DictReader(open(FRC_IN / 'production_per_floral_unit.csv'), delimiter=';'):
        FRC[r['Plant'].strip()] = (int(r['PlantNo']), float(r['Sugar_ug']), float(r['Pollen_ug']))
    MODELS = {int(p.stem) for p in config.MODELS.glob('*.joblib') if p.stem.isdigit()}

    def frc_match(t):
        base = re.sub(r'\b(agg\.?|and hybrids?|ornamental|s\.l\.)\b', '', t).strip()
        for k in (t, base, base.split('/')[0].strip()):
            if k in FRC:
                return k
        return None

    rows = []
    for t in sorted(set(ann['Garden']) | set(ann['Park'])):
        m = frc_match(t)
        sid, fs, fp = FRC[m] if m else (None, None, None)
        mo = months[t]; tot = sum(mo.values())
        rows.append(dict(taxon=t, family=TAX[t]['family'], fu=TAX[t]['floral_unit_definition'], tew_sug_ug=SUG[t],
                         tew_type=TAX[t]['sugar_data_type'],
                         garden_g=ann['Garden'][t] / 1e6, park_g=ann['Park'][t] / 1e6,
                         garden_fu_m2=fu_m2['Garden'][t], park_fu_m2=fu_m2['Park'][t],
                         months=' '.join(f'{k}:{100 * v / tot:.0f}' for k, v in sorted(mo.items())),
                         frc=m, frc_id=sid, frc_sug_ug=fs, frc_pol_ug=fp, model=(sid in MODELS) if sid else None))
    with open(W / 'garden_park_taxa.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    for lu, key in (('Garden', 'garden_g'), ('Park', 'park_g')):
        T = sum(r[key] for r in rows)
        ok = sum(r[key] for r in rows if r['frc'] and r['model'] and r['frc_sug_ug'] and r['frc_sug_ug'] > 0)
        nf = sum(r[key] for r in rows if r['frc'] and not r['model'])
        print(f'{lu}: {T:.2f} g/yr; FRC species with model and sugar: {100 * ok / T:.0f} %; FRC but no model: '
              f'{100 * nf / T:.0f} %; no FRC species: {100 * sum(r[key] for r in rows if not r["frc"]) / T:.0f} %')

    # ---- flowering months per taxon (detection rate per month over all 360 sites' visits)
    allc = []
    for r in list(openpyxl.load_workbook(SRC / 'Floral_abundance.xlsx', read_only=True)['Q2_Nine_land_uses']
                  .iter_rows(values_only=True))[1:]:
        if r[0]:
            allc.append((f'{r[0]} {r[1]} {r[2]}', r[3], r[4]))
    visits = collections.Counter()
    seen = set()
    for s, d, t in allc:
        if (s, d) not in seen:
            seen.add((s, d)); visits[d.month] += 1
    det = collections.defaultdict(collections.Counter)
    for (s, d, t) in set(allc):
        det[t][d.month] += 1
    print('visits per month (all land uses):', dict(sorted(visits.items())))

    def flower_months(t):
        rate = {m: det[t][m] / visits[m] for m in visits}
        mx = max(rate.values())
        return sorted(m for m, v in rate.items() if v >= 0.25 * mx), rate

    # reference windows of the modelled species (step 11): median start/end doy
    Wn = collections.defaultdict(list)
    for r in csv.DictReader(open(W / 'reference_windows.csv')):
        if r['status'] == 'ok' and r['end']:
            Wn[int(r['species_id'])].append((float(r['start']), float(r['end'])))
    WIN = {s: (statistics.median(a for a, b in v), statistics.median(b for a, b in v)) for s, v in Wn.items()}

    def months_to_doy(ms):
        return MDOY[min(ms)], MDOY[max(ms) + 1]

    def overlap(a, b):
        i = max(0, min(a[1], b[1]) - max(a[0], b[0])); u = max(a[1], b[1]) - min(a[0], b[0])
        return i / u if u else 0

    # ---- assign each taxon to an FRC species (own values) or a named pseudo-species (Tew sugar)
    FAM = {}
    for r in csv.DictReader(open(FRC_IN / 'species_lookup.csv')):
        FAM[int(r['SPECIES_ID'])] = (r['genus'], r['family'])
    BYID = {v[0]: (k, v[1], v[2]) for k, v in FRC.items()}

    def phen_ok(sid):
        return sid in WIN or PROXY.get(sid) in WIN

    def ratio(sid):
        _, s, p = BYID[sid]
        return p / s if s > 0 and p > 0 else None

    # pollen:sugar ratios (per floral unit, FRC) by genus and family
    gr, fr = collections.defaultdict(list), collections.defaultdict(list)
    for sid in BYID:
        q = ratio(sid)
        if q and sid in FAM:
            gr[FAM[sid][0]].append(q); fr[FAM[sid][1]].append(q)
    _q = sorted(q for v in fr.values() for q in v)
    ALLR = statistics.median(_q); QLO, QHI = _q[len(_q) // 4], _q[3 * len(_q) // 4]
    print(f'FRC pollen:sugar ratio median {ALLR:.2f}, IQR {QLO:.2f}-{QHI:.2f}')

    def pseudo_ratio(t, fam, own):
        g = t.split()[0]
        if own and ratio(own) and QLO <= ratio(own) <= QHI: return ratio(own), 'own FRC species'
        if g in gr and QLO <= statistics.median(gr[g]) <= QHI:
            return statistics.median(gr[g]), f'genus median (n={len(gr[g])})'
        return ALLR, 'all-FRC median'

    def carrier(t, fam, own):
        """modelled FRC species for the phenology: own species, congener, else best window overlap
        (same family preferred) with the taxon's flowering months in the Baldock visits."""
        if own and phen_ok(own): return own, 'own'
        g = t.split()[0]
        ms, _ = flower_months(t)
        tw = months_to_doy(ms)
        cands = [s for s in WIN if s in FAM]
        cong = [s for s in cands if FAM[s][0] == g]
        if cong:
            bc = max(cong, key=lambda s: overlap(tw, WIN[s]))
            if overlap(tw, WIN[bc]) >= 0.5: return bc, 'congener'
        fam_c = [s for s in cands if FAM[s][1] == fam]
        best_f = max(fam_c, key=lambda s: overlap(tw, WIN[s])) if fam_c else None
        best_a = max(cands, key=lambda s: overlap(tw, WIN[s]))
        if best_f and overlap(tw, WIN[best_f]) >= 0.5: return best_f, 'family, window match'
        return best_a, 'window match'

    comp = {lu: [] for lu in LU}
    KREF = []
    for r in rows:
        t = r['taxon']; m = frc_match(t) or ALIAS.get(t)
        own = FRC[m][0] if m else None
        for lu, key, fk in (('Garden', 'garden_g', 'garden_fu_m2'), ('Park', 'park_g', 'park_fu_m2')):
            A = r[key] * 1e6                      # ug m-2 yr-1
            S = r[fk]
            if S <= 0: continue
            if own and phen_ok(own) and BYID[own][1] > 0:
                comp[lu].append(dict(taxon=t, kind='FRC', sid=own, name=m, fnum=A / BYID[own][1], sugar_ug=A,
                                     pollen_ug=A / BYID[own][1] * max(BYID[own][2], 0), phen=own, note='FRC species'))
                if r['fu'] == 'single flower' and A > 0: KREF.append(A / BYID[own][1] / (S * 183))
            else:
                ph, how = carrier(t, r['family'], own)
                q, qhow = pseudo_ratio(t, r['family'], own)
                comp[lu].append(dict(taxon=t, kind='pseudo', sid=None, name=t, fnum=S * 183, sugar_ug=A,
                                     pollen_ug=A * q, phen=ph, note=f'phenology {how}: {BYID[ph][0]}; pollen {qhow}'))
    print('FRC floral units per Tew floral-unit-day (single flowers): median %.3f (n=%d)'
          % (statistics.median(KREF), len(KREF)))
    for lu in LU:
        C = comp[lu]; T = sum(c['sugar_ug'] for c in C); P = sum(c['pollen_ug'] for c in C)
        fr_ = sum(c['sugar_ug'] for c in C if c['kind'] == 'FRC') / T
        print(f'== {lu} (curve {LU[lu]}): sugar {T/1e6:.2f} g, pollen {P/1e6:.2f} g /m2/yr, {len(C)} taxa, '
              f'FRC-species share of sugar {100*fr_:.0f} %')
    with open(W / 'garden_park_comp.json', 'w') as f:
        json.dump(comp, f, default=str)


if __name__ == '__main__':
    main()
