"""
Step 06: Lamium album in the wasteland curve and the amenity grass curve.

  23  wasteland: Lamium album (FRC 142) added at 10 % of the curve's season sugar.
  83  amenity grass (new): the species shares of the background-grass curve 76 scaled to 0.07 g sugar/m2/yr
      (Hicks et al. 2016, amenity grass 0.49 mg/m2/day measured May-Sep).

The production table of step 05 is written back with its content unchanged (read and written with pandas, which
writes a few values in their shortest decimal form, e.g. 3.6679999999999997 -> 3.668); the later steps read this
copy.

Inputs (work_dir/habitats): stacks_grass_wasteland.csv (step 04), production_corrected.csv (step 05)
Outputs (work_dir/habitats): stacks_lamium_amenity.csv, stacks_lamium_amenity_changes.csv, production_rewritten.csv

Usage
    python build/habitats/06_wasteland_lamium_amenity_grass.py
"""
import pandas as pd

from almass_flower import config

W = config.path('work_dir') / 'habitats'
prod = None


def read(path):
    lines = [l.rstrip('\n') for l in open(path) if l.strip()]
    order, st, i = [], {}, 1
    while i < len(lines):
        hid, n = (int(x) for x in lines[i].split('\t')[:2])
        st[hid] = [l.split('\t') for l in lines[i + 1:i + 1 + n]]
        order.append(hid)
        i += 1 + n
    return order, st


def row(sid, density):
    q = prod.loc[sid]
    return [q['name'], str(int(sid)), repr(float(density)), str(q.pollen_mg), str(q.nectar_mg), str(q.sugar_mg),
            str(density * q.pollen_mg), str(density * q.nectar_mg), str(density * q.sugar_mg), '-1.0', '-1.0', '0.275',
            '0.725']


def sugar(rows):
    return sum(float(r[2]) * max(prod.loc[int(r[1]), 'sugar_mg'], 0) for r in rows if float(r[2]) > 0) / 1000


def main():
    global prod
    config.require('work_dir')
    prod = pd.read_csv(W / 'production_corrected.csv').set_index('species_id')
    log = []
    order, st = read(W / 'stacks_grass_wasteland.csv')
    # 23: Lamium album at 10 % of sugar
    for c in (23,):
        s0 = sugar(st[c])
        add = s0 * 0.10 / 0.90
        d = add * 1000 / prod.loc[142, 'sugar_mg']
        st[c] = [r for r in st[c] if int(r[1]) != 142] + [row(142, d)]
        log.append((str(c), 'Lamium album at 10 % of sugar', round(s0, 3), round(d, 2)))
    # 83 amenity grass: curve 76 shares scaled to 0.07 g/m2
    s76 = sugar(st[76])
    st[83] = [row(int(r[1]), float(r[2]) * 0.07 / s76) for r in st[76]]
    log.append(('83', 'amenity grass = curve 76 x 0.07/%.3f' % s76, '', 0.07))
    if 83 not in order:
        order.append(83)
    with open(W / 'stacks_lamium_amenity.csv', 'w') as f:
        f.write(f'{len(order)}\n')
        for h in order:
            f.write(f'{h}\t{len(st[h])}\n')
            for r in st[h]:
                f.write('\t'.join(r) + '\n')
    prod.reset_index().to_csv(W / 'production_rewritten.csv', index=False)
    lg = pd.DataFrame(log, columns=['curve', 'change', 'before', 'after'])
    lg.to_csv(W / 'stacks_lamium_amenity_changes.csv', index=False)
    for c in (23, 83):
        print(c, 'nominal sugar g/m2', round(sugar(st[c]), 3))
    print(lg.to_string(index=False))


if __name__ == '__main__':
    main()
