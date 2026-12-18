#!/usr/bin/env python3
"""
Step 13: the Danish habitat curves built from Danish or north-west European data, and the final composition file.

Curves written by this step (all others come from steps 01-07):
   3 deciduous forest   FRC CON_G1; Robinia pseudoacacia and Castanea sativa dropped; Tilia platyphyllos entered as
                        the native T. cordata, with the T. platyphyllos FRC density; ivy flowering factor 0.25 (only
                        climbing ivy flowers); tree covers scaled to the broadleaf shares of Skovstatistik 2023
                        (Table 1.5: beech, oak, ash, sycamore, birch, other broadleaves; within 'other' the FRC
                        proportions)
   4 coniferous forest  FRC CON_G3; ivy 0
   5 mixed forest       FRC CON_G4; as 3
  32 hedge, hedge bank  50 % woody belt (hedge species of the Danish EFSA 2019-20 flowering survey, 100 % flowering
                        canopy) + 50 % road-verge curve 17 (nutrient-rich hedge bottom)
  94 farm young forest  4 % woodland-edge shrubs (copse pool) + 0.5 x Danish fallow curve 75; planted trees give
                        no flowers (juvenile)
  95 copse              80 % copse/forest-edge pool + 20 % verge curve 17
  96 woodland margin    50 % / 50 %
  97 scrub              70 % / 30 %
  98 individual tree    the deciduous tree layer of curve 3 at 100 % canopy (national forest inventory shares)
  34 garden, 35 park    Baldock et al. 2019 counts x Tew et al. 2021 sugar (step 12); 84-93 = park 35 x green share
                        0.05, 0.15, ..., 0.95 (dense city blocks; the landscape gives each polygon its bin)
  29 riverside          NOVANA 6430 bank strips x NOVANA cover where present (step 10)
  24 permanent set-aside FRC Polish fallow 11-15 yr; goldenrod cover x 0.20 (Danish/Polish GBIF record share relative
                        to four companion tall herbs), split 19/81 % Solidago canadensis / S. gigantea (Danish
                        record ratio)
  77-81 NOVANA          heath, bog/fen, dry grassland, wet meadow, salt meadow: NOVANA plots grouped by their own
                        recorded habitat type (step 09)
  82 extensive pasture  15.8 % wet meadow, 15.0 % heath, 8.0 % bog/fen, 6.3 % dry grassland, 8.4 % salt meadow and
                        46.5 % permanent pasture curve 73 (shares of low-yield permanent grass in the protected-nature
                        types and outside them)
  42 conventional ley, 99 organic ley  white and red clover: heads per % clover dry matter from Cong et al. 2020
                        (1.5 white heads per % white-clover DM, 0.034 red heads per % red DM; 4 cuts) x clover DM
                        shares of Fontaine et al. 2022 (240 kg N: 15.6 % white, 12.6 % red; 120 kg N slurry: 28.1 %,
                        15.1 %) x Tew et al. 2021 sugar per head per 24 h (white 1,015.1 ug, red 2,226.8 ug) x 170 d,
                        converted to FRC florets with the FRC sugar per floret
Cover-based curves: floral units per m2 = cover / 100 x FRC floral-unit density at 100 % cover (monocarpic biennials
x 1/3); a species needs FRC production, an FRC density and a phenology model (gaps are listed).
Production table = step 05 table + FRC rows for species not yet in it (wind-pollinated pollen 0) + the named garden
and park pseudo-species (ids 5001 on; Tew sugar per floral-unit-day; nectar from the carrier's nectar:sugar ratio;
column phenology_model_of = carrier species).

Inputs (config keys): frc_dir, efsa_flowering_survey; work_dir/habitats: stacks_monocarpic.csv (step 07),
    production_rewritten.csv (step 06), novana_curves.csv (09), riverside_curve.csv (10), garden_park_comp.json and
    garden_park_taxa.csv (12); the list of phenology models of the repository
Outputs: <output_dir>/habitats/habitat_stacks_DK.csv (the composition file, = data/habitats/habitat_stacks_DK.csv);
    work_dir/habitats: production_habitats.csv (input of step 14), habitats_report.csv (season sugar and pollen per
    curve), habitats_gaps.csv (species left out and why), production_added.csv (FRC rows added)

Usage
    python build/habitats/13_danish_habitats.py
"""
import collections
import json

import pandas as pd

from almass_flower import config
from almass_flower.generator import PHENOLOGY_PROXY

FRC_IN = config.path('frc_dir')
IN = config.path('work_dir') / 'habitats'
MONO = {'Cirsium palustre', 'Daucus carota', 'Pastinaca sativa'}
WIND_FAMILIES = {'Poaceae', 'Cyperaceae', 'Juncaceae', 'Typhaceae'}
WIND_GENERA = {'Plantago', 'Betula', 'Quercus', 'Fagus', 'Fraxinus', 'Pinus', 'Picea', 'Abies', 'Larix', 'Populus',
               'Ulmus', 'Carpinus', 'Urtica', 'Rumex', 'Artemisia', 'Chenopodium', 'Atriplex', 'Juglans'}
IVY = 0.25
log, gaps = [], []


def key(s):
    return ' '.join(str(s).replace('_', ' ').split()[:2])


for _k in ('frc_dir', 'work_dir', 'output_dir', 'efsa_flowering_survey'):
    config.require(_k)

# ---------------- production ----------------
prod = pd.read_csv(IN / 'production_rewritten.csv')
prod['phenology_model_of'] = -1
frc = pd.read_csv(FRC_IN / 'production_per_floral_unit.csv', sep=';')
look = pd.read_csv(FRC_IN / 'species_lookup.csv', encoding='unicode_escape')
fam = look.drop_duplicates('genus').set_index('genus').family
NAME2ID = {key(n): int(i) for n, i in zip(prod.name, prod.species_id)}
for r in frc.itertuples():
    NAME2ID.setdefault(key(r.Plant), int(r.PlantNo))


def ensure_prod(sid):
    """add an FRC row (ug -> mg; wind-pollinated pollen 0, as in step 05) for an FRC species missing from the table"""
    global prod
    if sid in set(prod.species_id):
        return True
    f = frc[frc.PlantNo == sid]
    if f.empty:
        return False
    f = f.iloc[0]; g = key(f.Plant).split()[0]
    wind = fam.get(g) in WIND_FAMILIES or g in WIND_GENERA
    pol = -1.0 if f.Pollen_ug < 0 else (0.0 if wind else f.Pollen_ug / 1000)
    row = dict(species_id=sid, name=key(f.Plant).replace(' ', '_'), nectar_mg=max(f.Nectar_ug, -1000) / 1000,
               sugar_mg=max(f.Sugar_ug, -1000) / 1000, pollen_mg=pol, qual_honeybee=-1.0, qual_osmia=-1.0,
               qual_bumblebee=-1.0, score_species_name='', frc_production_row=True, phenology_model_of=-1)
    prod = pd.concat([prod, pd.DataFrame([row])], ignore_index=True)
    log.append(('production', row['name'], 'new row', '', '', 'FRC values (not in the production table)'))
    return True


dd = pd.read_csv(FRC_IN / 'floral_unit_density.csv', sep=';')
DENS = dd[dd.Density > 0].groupby('PlantNo').Density.max().to_dict()
DENS[NAME2ID['Tilia cordata']] = DENS[NAME2ID['Tilia platyphyllos']]       # FRC has no density for T. cordata
DENS[217] = 2094.0                                                         # Prunus avium (FRC 217)
DENS.setdefault(NAME2ID['Solidago gigantea'], DENS[NAME2ID['Solidago canadensis']])
# species with a phenology model, and those that use a congener's model
REG = {int(p.stem) for p in config.MODELS.glob('*.joblib') if p.stem.isdigit()} | set(PHENOLOGY_PROXY)


def P(sid):
    return prod.set_index('species_id').loc[sid]


def comp_from_cover(cov, curve, label, mono=True):
    """{name: cover %} -> [(sid, fnum)]: cover/100 x FRC density (x 1/3 monocarpic); gaps logged"""
    out = collections.defaultdict(float)
    for name, c in cov.items():
        if c <= 0:
            continue
        k = key(name); sid = NAME2ID.get(k)
        why = None
        if sid is None or not ensure_prod(sid):
            why = 'no FRC production'
        elif DENS.get(sid, 0) <= 0:
            why = 'no FRC density'
        elif sid not in REG:
            why = 'no phenology model'
        if why:
            gaps.append(dict(curve=curve, curve_name=label, species=k, cover_pct=c, reason=why)); continue
        out[sid] += c / 100 * DENS[sid] * (1 / 3 if mono and k in MONO else 1)
    return list(out.items())


def comp_from_fnum(rows, curve, label):
    """[(name, fnum)] -> [(sid, fnum)] (fnum already final)"""
    out = collections.defaultdict(float)
    for name, f in rows:
        k = key(name); sid = NAME2ID.get(k)
        why = None
        if sid is None or not ensure_prod(sid):
            why = 'no FRC production'
        elif sid not in REG and P(sid).phenology_model_of < 0:
            why = 'no phenology model'
        if why:
            gaps.append(dict(curve=curve, curve_name=label, species=k, fnum=f, reason=why)); continue
        out[sid] += f
    return list(out.items())


def scale(comp, f):
    return [(s, x * f) for s, x in comp]


def merge(*comps):
    out = collections.defaultdict(float)
    for c in comps:
        for s, x in c:
            out[s] += x
    return list(out.items())


# ---------------- composition of steps 01-07 ----------------
lines = [l for l in open(IN / 'stacks_monocarpic.csv').read().splitlines() if l.strip()]
BASE, order, i = {}, [], 1
while i < len(lines):
    hid, n = (int(x) for x in lines[i].split('\t')[:2])
    BASE[hid] = [(int(l.split('\t')[1]), float(l.split('\t')[2])) for l in lines[i + 1:i + 1 + n]]
    order.append(hid); i += 1 + n
NEW = {}

# ---------------- forest ----------------
NFI = {'beech': 88608, 'oak': 78529, 'ash': 10103, 'maple': 29275, 'birch': 50918, 'other': 70917}  # ha, Skovstatistik 2023
GROUP = {'Fagus sylvatica': 'beech', 'Quercus petraea': 'oak', 'Quercus robur': 'oak', 'Fraxinus excelsior': 'ash',
         'Acer pseudoplatanus': 'maple', 'Betula pendula': 'birch', 'Betula pubescens': 'birch',
         'Carpinus betulus': 'other', 'Alnus glutinosa': 'other', 'Tilia cordata': 'other', 'Acer campestre': 'other',
         'Acer platanoides': 'other', 'Prunus avium': 'other', 'Sorbus aucuparia': 'other', 'Ulmus glabra': 'other',
         'Populus tremula': 'other', 'Prunus padus': 'other', 'Salix caprea': 'other'}


def frc_habitat(code):
    return pd.read_csv(FRC_IN / 'habitats' / 'BIOEUNIS' / 'BIOEUNIS_CON' / f'{code}.csv', sep=';')


def forest(code, ivy_f, nfi):
    c = frc_habitat(code)
    c['Plant'] = c.Plant.str.strip().replace({'Tilia platyphyllos': 'Tilia cordata'})
    c = c[~c.Plant.isin(['Robinia pseudoacacia', 'Castanea sativa'])].groupby('Plant').AverageCover.sum()
    if 'Hedera helix' in c: c['Hedera helix'] *= ivy_f
    if nfi:
        g = c.index.map(GROUP); bl = c[g.notna()].sum(); tot = sum(NFI.values())
        for grp, ha in NFI.items():
            m = g == grp; cur = c[m].sum()
            if cur > 0: c[m] *= bl * ha / tot / cur
    return c.to_dict()


NEW[3] = ('DK_FOREST_DECIDUOUS', comp_from_cover(forest('CON_G1', IVY, True), 3, 'deciduous forest'))
NEW[4] = ('DK_FOREST_CONIFER', comp_from_cover(forest('CON_G3', 0.0, False), 4, 'coniferous forest'))
NEW[5] = ('DK_FOREST_MIXED', comp_from_cover(forest('CON_G4', IVY, True), 5, 'mixed forest'))

# ---------------- woody habitats ----------------
rp = pd.read_csv(config.path('efsa_flowering_survey'))
PX = {'Crataegus laevigata': 'Crataegus monogyna', 'Prunus cerasifera': 'Prunus divaricata', 'Malus sp.': 'Malus domestica',
      'Malus sargentii': 'Malus domestica', 'Salix sp. male': 'Salix caprea', 'Salix sp. female': 'Salix caprea'}


def efsa_pool(toles):
    """woody species score = polygon frequency x mean abundance class; covers sum to 100 % (flowering canopy)"""
    x = rp[rp.tole.isin(toles) & rp.vegetativeType.isin(['Shrub', 'Tree'])]
    n = x.polygonID.nunique()
    g = x.groupby('sampMatCode').agg(p=('polygonID', 'nunique'), a=('abundanceClass', 'mean'))
    g['score'] = g.p / n * g.a; g.index = [PX.get(i, i) for i in g.index]; g = g.groupby(level=0).score.sum()
    cov = (100 * g / g.sum()).to_dict()
    if 'Hedera helix' in cov: cov['Hedera helix'] *= IVY
    return cov


hedge_pool = efsa_pool([130, 140])                   # hedges
edge_pool = efsa_pool([60, 40, 50, 41, 217, 70])     # forest edges and copses
c17 = BASE[17]
NEW[32] = ('DK_HEDGE', merge(scale(comp_from_cover(hedge_pool, 32, 'hedge'), 0.5), scale(c17, 0.5)))
pool = comp_from_cover(edge_pool, 95, 'copse/edge pool')
NEW[95] = ('DK_COPSE', merge(scale(pool, 0.8), scale(c17, 0.2)))
NEW[96] = ('DK_WOODLAND_MARGIN', merge(scale(pool, 0.5), scale(c17, 0.5)))
NEW[97] = ('DK_SCRUB', merge(scale(pool, 0.7), scale(c17, 0.3)))
NEW[94] = ('DK_FARM_YOUNG_FOREST', merge(scale(pool, 0.04), scale(BASE[75], 0.5)))
c1 = frc_habitat('CON_G1')
c1['Plant'] = c1.Plant.str.strip().replace({'Tilia platyphyllos': 'Tilia cordata'})
oth = c1[c1.Plant.isin(['Carpinus betulus', 'Alnus glutinosa', 'Tilia cordata', 'Acer campestre', 'Acer platanoides',
                        'Prunus avium', 'Sorbus aucuparia'])].groupby('Plant').AverageCover.sum()
TREES = {'Fagus sylvatica': 88608, 'Quercus robur': 78529, 'Fraxinus excelsior': 10103, 'Acer pseudoplatanus': 29275,
         'Betula pendula': 50918}
tot = sum(TREES.values()) + 70917
tree = {k: 100 * v / tot for k, v in TREES.items()}
tree.update({k: 100 * 70917 / tot * v / oth.sum() for k, v in oth.items()})
NEW[98] = ('DK_INDIVIDUAL_TREE', comp_from_cover(tree, 98, 'individual tree'))

# ---------------- garden and park ----------------
gp = json.load(open(IN / 'garden_park_comp.json'))
FORCE_PSEUDO = {'Leontodon saxatilis', 'Leontodon hispidus', 'Euphorbia amygdaloides and hybrids',
                'Euphorbia cyparissias', 'Euphorbia peplus', 'Euphorbia helioscopia'}   # FRC sugar/pollen units differ
pseudo_id, PSEUDO = 5001, {}
QLO, QHI, QMED = 0.20, 2.14, 0.65        # FRC pollen:sugar ratio per floral unit: inter-quartile range, median
pv = prod.set_index('species_id')


def garden_curve(lu, cid, label):
    global pseudo_id
    rows = collections.defaultdict(float)
    for c in gp[lu]:
        A = c['sugar_ug']
        frc_ok = c['kind'] == 'FRC' and c['taxon'] not in FORCE_PSEUDO
        if frc_ok:
            sid = int(c['sid']); s = float(pv.loc[sid].sugar_mg) * 1000
            if s > 0:
                rows[sid] += A / s; continue
        # pseudo-species: Tew sugar per floral-unit-day, fnum = standing FU m-2 x 183 (or FRC route converted)
        t = c['taxon']
        if t not in PSEUDO:
            carrier = int(c['phen']) if c['kind'] == 'pseudo' else int(c['sid'])
            ensure_prod(carrier)
            cr = prod.set_index('species_id').loc[carrier]
            ratio = (c['pollen_ug'] / A) if A > 0 else QMED
            if c['kind'] == 'FRC':          # forced pseudo: pollen:sugar bounded like the other pseudo taxa
                fr = cr.pollen_mg / cr.sugar_mg if cr.sugar_mg > 0 and cr.pollen_mg > 0 else QMED
                ratio = fr if QLO <= fr <= QHI else QMED
            nec_ratio = cr.nectar_mg / cr.sugar_mg if cr.sugar_mg > 0 and cr.nectar_mg > 0 else 1 / 0.35
            PSEUDO[t] = dict(species_id=pseudo_id, name=t.replace(' ', '_').replace('/', '-')[:60],
                             sugar_ug_day=None, ratio=ratio, nec_ratio=nec_ratio, carrier=carrier)
            pseudo_id += 1
        ps = PSEUDO[t]
        sug_fu = TEW[t]                     # Tew 2021 ug sugar per floral unit per 24 h
        ps['sugar_ug_day'] = sug_fu
        rows[ps['species_id']] += A / sug_fu if sug_fu > 0 else 0.0   # floral-unit-days m-2 yr-1
    return [(s, f) for s, f in rows.items()]


tew_tab = pd.read_csv(IN / 'garden_park_taxa.csv')
TEW = {r.taxon: float(r.tew_sug_ug) for r in tew_tab.itertuples()}
g34 = garden_curve('Garden', 34, 'garden')
g35 = garden_curve('Park', 35, 'park')
for t, ps in PSEUDO.items():
    s = ps['sugar_ug_day'] / 1000
    prod = pd.concat([prod, pd.DataFrame([dict(species_id=ps['species_id'], name=ps['name'], nectar_mg=s * ps['nec_ratio'],
                                               sugar_mg=s, pollen_mg=s * ps['ratio'], qual_honeybee=-1.0, qual_osmia=-1.0,
                                               qual_bumblebee=-1.0, score_species_name='', frc_production_row=False,
                                               phenology_model_of=ps['carrier'])])], ignore_index=True)
NEW[34] = ('DK_GARDEN_TEW', g34)
NEW[35] = ('DK_URBANPARK_TEW', g35)
for k in range(10):
    NEW[84 + k] = (f'DK_URBANPARK_GREEN{k}', scale(g35, 0.05 + 0.1 * k))

# ---------------- riverside ----------------
rv = pd.read_csv(IN / 'riverside_curve.csv')
NEW[29] = ('DK_RIVERSIDE_6430', comp_from_fnum(list(zip(rv.entered_as, rv.fnum)), 29, 'riverside'))

# ---------------- permanent set-aside ----------------
fa = pd.read_csv(FRC_IN / 'habitats' / 'Man_made_non_cropped' / 'FALLOWS11_15YRS_PL.csv', sep=';')
fa = dict(zip(fa.Plant.str.strip(), fa.AverageCover))
sol = fa.pop('Solidago canadensis') * 0.20
fa['Solidago canadensis'] = sol * 1113 / (1113 + 4683); fa['Solidago gigantea'] = sol * 4683 / (1113 + 4683)
NEW[24] = ('DK_PERM_SETASIDE', comp_from_cover(fa, 24, 'permanent set-aside'))

# ---------------- NOVANA habitats by their own recorded type ----------------
nv = pd.read_csv(IN / 'novana_curves.csv')
names = {77: 'DK_HEATH', 78: 'DK_BOG_FEN', 79: 'DK_DRY_GRASSLAND', 80: 'DK_WET_MEADOW', 81: 'DK_SALT_MEADOW'}
for cid, nm in names.items():
    g = nv[nv.curve == cid]
    NEW[cid] = (nm, comp_from_fnum(list(zip(g.species, g.fnum)), cid, nm))
W82 = {80: 0.158, 77: 0.150, 78: 0.080, 79: 0.063, 81: 0.084}
NEW[82] = ('DK_EXT_PASTURE', merge(*[scale(NEW[c][1], w) for c, w in W82.items()], scale(BASE[73], 0.465)))

# ---------------- clover-grass leys ----------------
WR, RD = NAME2ID['Trifolium repens'], NAME2ID['Trifolium pratense']
SW, SR = 1015.1, 2226.8          # Tew 2021 ug sugar per head per 24 h
HW, HR = 1.5, 0.034               # heads per % clover DM (Cong 2020, 4 cuts)
for cid, nm, wc, rc in ((42, 'DK_LEY_CONVENTIONAL', 15.6, 12.6), (99, 'DK_LEY_ORGANIC', 28.1, 15.1)):
    w_sug = HW * wc * SW * 170; r_sug = HR * rc * SR * 170
    NEW[cid] = (nm, [(WR, w_sug / (P(WR).sugar_mg * 1000)), (RD, r_sug / (P(RD).sugar_mg * 1000))])

# ---------------- write ----------------
OUT = config.path('output_dir') / 'habitats'
OUT.mkdir(parents=True, exist_ok=True)
prod = prod.drop_duplicates('species_id', keep='first')
prod.to_csv(IN / 'production_habitats.csv', index=False)
pv = prod.set_index('species_id')
stacks = {h: BASE[h] for h in order}
stacks.update({h: c for h, (_, c) in NEW.items()})
order = sorted(stacks)
rep = []
with open(OUT / 'habitat_stacks_DK.csv', 'w') as f:
    f.write(f'{len(order)}\n')
    for h in order:
        comp = [(s, x) for s, x in stacks[h] if x > 0]
        f.write(f'{h}\t{len(comp)}\n')
        for s, x in sorted(comp, key=lambda t: -t[1]):
            q = pv.loc[s]
            f.write('\t'.join(str(v) for v in [q['name'], int(s), x, q.pollen_mg, q.nectar_mg, q.sugar_mg,
                                                  x * q.pollen_mg, x * q.nectar_mg, x * q.sugar_mg,
                                                  -1.0, -1.0, 0.275, 0.725]) + '\n')
        sug = sum(x * max(pv.loc[s].sugar_mg, 0) for s, x in comp) / 1000
        pol = sum(x * max(pv.loc[s].pollen_mg, 0) for s, x in comp) / 1000
        top = sorted(comp, key=lambda t: -t[1] * max(pv.loc[t[0]].sugar_mg, 0))[:4]
        rep.append(dict(curve=h, name=NEW[h][0] if h in NEW else 'steps 01-07', built_here=h in NEW, species=len(comp),
                        sugar_g=round(sug, 3), pollen_g=round(pol, 3),
                        top_sugar='; '.join(str(pv.loc[s]['name']) for s, _ in top)))
pd.DataFrame(rep).to_csv(IN / 'habitats_report.csv', index=False)
pd.DataFrame(gaps).to_csv(IN / 'habitats_gaps.csv', index=False)
pd.DataFrame(log, columns=['table', 'species', 'field', 'old', 'new', 'reason']).to_csv(
    IN / 'production_added.csv', index=False)
r = pd.DataFrame(rep)
print(r[r.built_here].to_string(index=False))
print('gaps:', len(gaps), 'pseudo-species:', len(PSEUDO), 'new FRC rows:', len(log))
print('wrote', OUT / 'habitat_stacks_DK.csv')
