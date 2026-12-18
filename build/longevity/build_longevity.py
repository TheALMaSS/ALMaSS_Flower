#!/usr/bin/env python3
"""Single-flower longevity (days) for every species of the Danish habitat curves that gives nectar or pollen, and for
the flowering crops, from the database behind the FRC production values:

  Filipiak M., Walczynska A., Denisow B., Petanidou T., Ziolkowska E. (2022) Phenology and production of pollen,
  nectar, and sugar in 1612 plant species from various environments. Ecology 103(7): e3705. doi 10.1002/ecy.3705.
  Data: Zenodo doi 10.5281/zenodo.5862277 (v1, 2022-01-17), CC BY 4.0 (checked on the record
  2026-12-18; an earlier note here said CC-BY-NC-SA 4.0, which was wrong).

Column used: 'flower longevity [days]' (807 records, 448 species). Per species the median over its records.
Matching on the binomial (first two words; 'x' hybrids keep three; 'spp'/'sp' names are genus-level).
Fill order for species without a record: species -> genus median -> family median -> overall median.
Family: FRC lookup (species_lookup.csv), else the database's 'plant family' of the genus, else the GBIF backbone
(genus match, https://api.gbif.org/v1/species/match; needs internet).
Garden/park taxa (ids 5001+) without their own value take their genus, else their phenology carrier species.
The crop rows give the longevity column of data/crops/DK_crop_pn_curves.csv (copied by hand).

Inputs (config keys): filipiak_db (the database CSV from Zenodo), frc_dir (species_lookup.csv);
  --production (default work_dir/habitats/production_habitats.csv, the production table of build/habitats step 13,
    before step 14: Lolium perenne and Holcus lanatus still have pollen there and so have a row in the table)
  --stacks (default <output_dir>/habitats/habitat_stacks_DK.csv)
Outputs: <output_dir>/longevity/flower_longevity.csv (= data/longevity/flower_longevity.csv),
  work_dir/longevity/flower_longevity_summary.txt

Usage: python build/longevity/build_longevity.py [--production CSV] [--stacks CSV]
"""
import argparse
import collections
import json
import urllib.parse
import urllib.request

import pandas as pd

from almass_flower import config

# crops: curve id -> (label, binomial used for longevity)
CROPS = {10001: ('Winter rape', 'Brassica napus'), 10004: ('Potato', 'Solanum tuberosum'),
         10005: ('Maize', 'Zea mays'), 10008: ('Peas', 'Pisum sativum'),
         10009: ('Field (faba) bean', 'Vicia faba'), 10010: ('Whole-crop legumes', 'Pisum sativum'),
         10017: ('White clover seed', 'Trifolium repens')}


def binomial(name):
    w = str(name).replace('_', ' ').replace('×', 'x').split()
    if not w:
        return '', ''
    genus = w[0]
    if len(w) == 1 or w[1].lower().rstrip('.') in ('spp', 'sp', 'species') or w[1].startswith('('):
        return genus, ''
    if w[1] == 'x' and len(w) > 2:
        return genus, f'{genus} x {w[2]}'
    return genus, f'{genus} {w[1]}'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--production', help='production table (default: build/habitats step 13 output)')
    ap.add_argument('--stacks', help='habitat composition (default: build/habitats step 13 output)')
    a = ap.parse_args()
    prod_csv = a.production or config.require('work_dir') / 'habitats' / 'production_habitats.csv'
    stacks_csv = a.stacks or config.require('output_dir') / 'habitats' / 'habitat_stacks_DK.csv'
    lookup_csv = config.require('frc_dir') / 'species_lookup.csv'
    out_tab = config.require('output_dir') / 'longevity'
    out_sum = config.require('work_dir') / 'longevity'
    out_tab.mkdir(parents=True, exist_ok=True); out_sum.mkdir(parents=True, exist_ok=True)

    # ---- database ----
    db = pd.read_csv(config.require('filipiak_db'), sep=None, engine='python', encoding='cp1250')
    col = db.columns
    L = 'flower longevity [days]'
    db['L'] = pd.to_numeric(db[L].astype(str).str.replace(',', '.').str.strip(), errors='coerce')
    db['genus'], db['bin'] = zip(*db['plant species'].map(binomial))
    src_cols = [c for c in col if c.startswith('literature source')]
    rec = db.dropna(subset=['L'])
    rec = rec[rec.L > 0]
    sp_val = rec.groupby('bin').L.median()
    sp_n = rec.groupby('bin').L.size()
    sp_src = rec.groupby('bin')[src_cols[0]].agg(lambda s: '; '.join(sorted({str(x) for x in s if str(x) != 'nan'}))[:200])
    gen_val = rec.groupby('genus').L.median()
    gen_n = rec.groupby('genus').L.size()
    db_family = db.dropna(subset=['plant family']).groupby('genus')['plant family'].agg(lambda s: s.mode().iloc[0])
    rec_fam = rec.assign(fam=rec.genus.map(db_family)).dropna(subset=['fam'])
    fam_val = rec_fam.groupby('fam').L.median()
    fam_n = rec_fam.groupby('fam').L.size()
    overall = float(rec.L.median())

    # ---- our species ----
    prod = pd.read_csv(prod_csv)
    lookup = pd.read_csv(lookup_csv)
    lk_family = lookup.dropna(subset=['family']).groupby('genus').family.agg(lambda s: s.mode().iloc[0])
    used = set()
    for line in open(stacks_csv).read().splitlines()[1:]:
        x = line.split('\t')
        if line and len(x) > 2:
            used.add(int(x[1]))
    p = prod[prod.species_id.isin(used)].copy()
    p = p[(p.sugar_mg > 0) | (p.pollen_mg > 0)]
    gbif_cache = {}

    def family_of(genus):
        if genus in lk_family.index:
            return lk_family[genus], 'FRC lookup'
        if genus in db_family.index:
            return db_family[genus], 'database'
        if genus not in gbif_cache:
            try:
                u = 'https://api.gbif.org/v1/species/match?rank=GENUS&name=' + urllib.parse.quote(genus)
                r = json.load(urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent': 'almass-flower/1.0'}),
                                                     timeout=30))
                gbif_cache[genus] = r.get('family') if r.get('matchType') != 'NONE' else None
            except Exception:
                gbif_cache[genus] = None
        return gbif_cache[genus], 'GBIF backbone'

    rows = []
    for r in p.itertuples():
        genus, b = binomial(r.name)
        fam, fam_src = family_of(genus)
        if b and b in sp_val.index:
            v, lvl, n, s = sp_val[b], 'species', int(sp_n[b]), sp_src.get(b, '')
        elif genus in gen_val.index:
            v, lvl, n, s = gen_val[genus], 'genus', int(gen_n[genus]), f'genus median ({genus})'
        elif r.species_id >= 5001 and r.phenology_model_of > 0 and binomial(
                prod.set_index('species_id').name.get(int(r.phenology_model_of), ''))[1] in sp_val.index:
            cb = binomial(prod.set_index('species_id').name.get(int(r.phenology_model_of)))[1]
            v, lvl, n, s = sp_val[cb], 'carrier species', int(sp_n[cb]), f'phenology carrier {cb}'
        elif fam and fam in fam_val.index:
            v, lvl, n, s = fam_val[fam], 'family', int(fam_n[fam]), f'family median ({fam})'
        else:
            v, lvl, n, s = overall, 'overall', len(rec), 'overall median of the database'
        rows.append(dict(species_id=r.species_id, name=r.name, kind='habitat', genus=genus, family=fam or '',
                         family_source=fam_src if fam else '', longevity_days=round(float(v), 2), level=lvl,
                         n_records=n, sources=s))
    for cid, (lab, b) in CROPS.items():
        genus = b.split()[0]
        if b in sp_val.index:
            v, lvl, n, s = sp_val[b], 'species', int(sp_n[b]), sp_src.get(b, '')
        elif genus in gen_val.index:
            v, lvl, n, s = gen_val[genus], 'genus', int(gen_n[genus]), f'genus median ({genus})'
        else:
            fam, _ = family_of(genus)
            v, lvl, n, s = (fam_val[fam], 'family', int(fam_n[fam]), f'family median ({fam})') if fam in fam_val.index \
                else (overall, 'overall', len(rec), 'overall median of the database')
        rows.append(dict(species_id=cid, name=f'{lab} ({b})', kind='crop', genus=genus, family='', family_source='',
                         longevity_days=round(float(v), 2), level=lvl, n_records=n, sources=s))
    res = pd.DataFrame(rows)
    res.to_csv(out_tab / 'flower_longevity.csv', index=False)

    # ---- summary weighted by floral units in the curves ----
    fn = collections.Counter()
    for line in open(stacks_csv).read().splitlines()[1:]:
        x = line.split('\t')
        if line and len(x) > 2:
            fn[int(x[1])] += float(x[2])
    h = res[res.kind == 'habitat'].copy()
    h['fu'] = h.species_id.map(fn)
    w = h.groupby('level').fu.sum()
    lines = [f'database records with longevity: {len(rec)} ({rec.bin.nunique()} species); overall median {overall} d',
             f'habitat species (nectar or pollen): {len(h)}; crops: {(res.kind == "crop").sum()}',
             'level counts: ' + str(h.level.value_counts().to_dict()),
             'share of floral units by level (%): ' + str((100 * w / w.sum()).round(1).to_dict()),
             f'floral-unit-weighted mean longevity: {(h.longevity_days * h.fu).sum() / h.fu.sum():.2f} d; '
             f'species median {h.longevity_days.median():.2f} d, range {h.longevity_days.min()}-{h.longevity_days.max()}']
    open(out_sum / 'flower_longevity_summary.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    print('wrote', out_tab / 'flower_longevity.csv')


if __name__ == '__main__':
    main()
