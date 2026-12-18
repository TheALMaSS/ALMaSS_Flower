"""
Step 04: background grass (curve 76, new) and wasteland (curve 23, rebuilt), given as sugar shares per species and
a season total (g sugar per m2 per year). The density (floral units per m2) of each species is
share x total / sugar per floral unit (step 02 production table).

- Curve 76, background grass (ALMaSS 210 UnknownGrass; mown or grazed farmyard, lawn and paddock grass):
  0.5 g/m2/yr (Hicks et al. 2016 amenity grass ~0.1; Timberlake et al. 2019 permanent pasture 0.27).
- Curve 23, wasteland (ALMaSS 209): Danish grassy ruderal edges near buildings, 1.5 g/m2/yr (Timberlake field margins
  1.68; Tew UK gardens 3.2). Lamium album is added to it in step 06.
Grasses, nettle, mugwort and tansy carry no nectar data and are not listed.

Inputs (work_dir/habitats): stacks_danish_fallow.csv (step 03), production_frc.csv (step 02)
Output (work_dir/habitats): stacks_grass_wasteland.csv

Usage
    python build/habitats/04_grass_wasteland.py
"""
import pandas as pd

from almass_flower import config

STACKS = {
    76: (0.5, {"Trifolium_repens": 0.45, "Taraxacum_officinale": 0.20, "Cirsium_arvense": 0.15,
               "Ranunculus_repens": 0.08, "Prunella_vulgaris": 0.06, "Ranunculus_acris": 0.04,
               "Bellis_perennis": 0.02}),
    23: (1.5, {"Cirsium_arvense": 0.30, "Trifolium_repens": 0.20, "Rubus_fruticosus": 0.20,
               "Chamaenerion": 0.15, "Taraxacum_officinale": 0.10, "Senecio_jacobaea": 0.05}),
}


def read(path):
    lines = [ln.rstrip("\n") for ln in open(path) if ln.strip()]
    order, stacks, i = [], {}, 1
    while i < len(lines):
        hid, n = (int(x) for x in lines[i].split()[:2])
        stacks[hid] = lines[i + 1:i + 1 + n]
        order.append(hid)
        i += 1 + n
    assert len(order) == int(lines[0].split()[0])
    return order, stacks


def main():
    w = config.require("work_dir") / "habitats"
    order, stacks = read(w / "stacks_danish_fallow.csv")
    prod = pd.read_csv(w / "production_frc.csv")
    for hid, (total, shares) in STACKS.items():
        assert abs(sum(shares.values()) - 1.0) < 1e-9, hid
        rows = []
        for name, share in shares.items():
            hit = prod[prod.name.str.startswith(name)]
            assert len(hit) >= 1, name
            r = hit.iloc[0]
            assert r.sugar_mg > 0, name
            dens = share * total * 1000.0 / r.sugar_mg  # g -> mg
            vals = [r["name"], int(r.species_id), dens, r.pollen_mg, r.nectar_mg, r.sugar_mg,
                    dens * r.pollen_mg, dens * r.nectar_mg, dens * r.sugar_mg, -1.0, -1.0, 0.275, 0.725]
            rows.append("\t".join(str(v) for v in vals))
            print(f"curve {hid}: {r['name']:28s} share {share:4.2f}  density {dens:10.1f} /m2")
        if hid not in stacks:
            order.append(hid)
        stacks[hid] = rows
    with open(w / "stacks_grass_wasteland.csv", "w") as f:
        f.write(f"{len(order)}\n")
        for h in order:
            f.write(f"{h}\t{len(stacks[h])}\n")
            for r in stacks[h]:
                f.write(r + "\n")


if __name__ == "__main__":
    main()
