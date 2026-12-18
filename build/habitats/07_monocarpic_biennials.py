"""
Step 07: flowering fraction 1/3 for monocarpic biennials in the cover-based curves.

In curves whose densities are species cover x FRC floral-unit density at full cover, the cover of a monocarpic
biennial includes rosettes that do not flower that year. The FRC densities were measured inside flowering populations
(Baude et al. 2016 method), so they already hold the rosettes of a flowering patch, but not the cover in non-flowering
patches and years. Field data: 53-80 % of rosettes of one year and older delay flowering in Cirsium vulgare (de Jong &
Klinkhamer 1988); C. palustre flowers once after 2-3 years in mown meadows (Falinska 1997) and after about five
seasons in a Danish spring area (Ballegaard & Warncke 1985); Daucus carota takes several years to mature in grassland
(Verkaar & Schenkeveld 1984). Factor 1/3 for Cirsium palustre, Daucus carota and Pastinaca sativa.
This step applies it to the cover-based curves of the base composition: road verges 17, woodlots 20, field margins 27.
The cover-based curves built later (NOVANA habitats step 09, riverside step 10, forest, woody habitats and set-aside
step 13) apply it themselves.

Input (work_dir/habitats): stacks_lamium_amenity.csv (step 06)
Outputs (work_dir/habitats): stacks_monocarpic.csv, stacks_monocarpic_changes.csv

Usage
    python build/habitats/07_monocarpic_biennials.py
"""
import pandas as pd

from almass_flower import config

FACTOR = 1 / 3
COVER_CURVES = {17, 20, 27}
MONOCARPIC = {'Cirsium_palustre', 'Daucus_carota', 'Pastinaca_sativa'}


def main():
    W = config.require('work_dir') / 'habitats'
    lines = [l.rstrip('\n') for l in open(W / 'stacks_lamium_amenity.csv') if l.strip()]
    out, log, i = [lines[0]], [], 1
    while i < len(lines):
        c, n = (int(x) for x in lines[i].split('\t')[:2])
        out.append(lines[i])
        for l in lines[i + 1:i + 1 + n]:
            r = l.split('\t')
            if c in COVER_CURVES and r[0] in MONOCARPIC:
                d0 = float(r[2])
                d = d0 * FACTOR
                r[2] = repr(d)
                for k in (6, 7, 8):          # season totals per m2 = density x per-unit pollen, nectar, sugar
                    r[k] = repr(d * float(r[k - 3]))
                log.append((c, r[0], d0, d))
                l = '\t'.join(r)
            out.append(l)
        i += 1 + n
    open(W / 'stacks_monocarpic.csv', 'w').write('\n'.join(out) + '\n')
    lg = pd.DataFrame(log, columns=['curve', 'species', 'density_before', 'density_after'])
    lg.to_csv(W / 'stacks_monocarpic_changes.csv', index=False)
    print(lg.round(3).to_string(index=False))


if __name__ == '__main__':
    main()
