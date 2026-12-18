"""
Step 03: Danish fallow curve 75 for rotational set-aside (brak).

Danish rotational set-aside is a grass sward with white clover, thistles, dandelion and mayweed (EFSA-DK flowering
survey Jul-Aug: Tripleurospermum, Cirsium, Trifolium repens), not the Polish 1-2-year fallow of curve 22 (whose
sugar is half from the wetland plant Stachys palustris). Curve 75 takes the species rows (densities in floral units
per m2) of the base composition: Trifolium repens, Taraxacum officinale, Sonchus arvensis and Achillea millefolium
from curve 22 (FRC FALLOWS1_2YRS_PL); Cirsium arvense and Trifolium pratense from curve 23 (FRC FALLOWS3_5YRS_PL).
Grasses carry no nectar and are not listed; Tripleurospermum/Matricaria has no production data and is left out.
The rows are copied whole (all 13 columns). Curve 22 itself is kept for the perennial flower set-aside.

Input (work_dir/habitats): stacks_frc_base.csv (step 01)
Output (work_dir/habitats): stacks_danish_fallow.csv

Usage
    python build/habitats/03_danish_fallow.py
"""
from almass_flower import config

DK_FALLOW = 75
FALLOW_SPECIES = [("Trifolium_repens", 22), ("Taraxacum_officinale", 22), ("Sonchus_arvensis", 22),
                  ("Achillea_millefolium", 22), ("Cirsium_arvense", 23), ("Trifolium_pratense", 23)]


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


def row(stacks, stack, name):
    hits = [r for r in stacks[stack] if r.split("\t")[0] == name] or \
           [r for r in stacks[stack] if r.split("\t")[0].startswith(name + "_")]
    assert len(hits) == 1, (stack, name)
    return hits[0]


def main():
    w = config.require("work_dir") / "habitats"
    order, stacks = read(w / "stacks_frc_base.csv")
    assert DK_FALLOW not in stacks
    fallow = [row(stacks, s, n) for n, s in FALLOW_SPECIES]
    sugar = sum(float(p.split("\t")[2]) * float(p.split("\t")[5]) for p in fallow) / 1000.0
    print(f"curve {DK_FALLOW}: season sugar {sugar:.3f} g/m2")
    stacks[DK_FALLOW] = fallow
    order.append(DK_FALLOW)
    with open(w / "stacks_danish_fallow.csv", "w") as f:
        f.write(f"{len(order)}\n")
        for h in order:
            f.write(f"{h}\t{len(stacks[h])}\n")
            for r in stacks[h]:
                f.write(r + "\n")


if __name__ == "__main__":
    main()
