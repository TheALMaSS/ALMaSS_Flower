"""
Step 14: pollen 0 for the two grasses that escape the wind-pollination rule, and the final production table.

Lolium perenne (1061) and Holcus lanatus (1053) enter the production table in step 13 as FRC rows. Step 13 (like
step 05) recognises wind-pollinated species by the family of their genus in the FRC species lookup; these two genera
are not in the lookup, so the rows keep FRC's pollen value. Like all grasses they are set to pollen 0 here. Only the
pollen_mg field of the two rows changes; every other byte of the table is kept. (The composition file of step 13
carries the per-unit values of its species rows for reference only; the generator reads species id and density.)
The two grasses have no phenology model of their own, so the change does not alter any habitat table value.

Input (work_dir/habitats): production_habitats.csv (step 13)
Output: <output_dir>/production/species_production.csv (= data/production/species_production.csv)

Usage
    python build/habitats/14_grass_pollen.py
"""
import csv
import io

from almass_flower import config

GRASSES = {1061: 'Lolium_perenne', 1053: 'Holcus_lanatus'}


def main():
    src = config.require('work_dir') / 'habitats' / 'production_habitats.csv'
    out = config.require('output_dir') / 'production' / 'species_production.csv'
    out.parent.mkdir(parents=True, exist_ok=True)
    text = src.read_text()
    rows = list(csv.reader(io.StringIO(text)))
    head = rows[0]
    i_id, i_name, i_pol = head.index('species_id'), head.index('name'), head.index('pollen_mg')
    lines = text.splitlines(keepends=True)
    assert len(lines) == len(rows)
    done = set()
    for k, r in enumerate(rows[1:], start=1):
        sid = int(r[i_id])
        if sid in GRASSES:
            assert r[i_name] == GRASSES[sid], r
            print(f'{r[i_name]}: pollen_mg {r[i_pol]} -> 0.0')
            r[i_pol] = '0.0'
            buf = io.StringIO()
            csv.writer(buf, lineterminator='\n').writerow(r)
            lines[k] = buf.getvalue()
            done.add(sid)
    assert done == set(GRASSES), done
    out.write_text(''.join(lines))
    print('wrote', out)


if __name__ == '__main__':
    main()
