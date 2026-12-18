"""
Step 08: NOVANA vascular-plant records from the Naturdatabasen Darwin Core archive (GBIF dataset 67fabcac,
CC-BY 4.0).

Output (gzip CSV): eventId, date, lat, lon, unc_m, locality, name, pins (number of the 16 pin-point hits; empty if
the record is a circle-frequency record), cover_field (Daekning: 5 m / 15 m circle, outside circle).

Input (config key): naturdata_dwca (the GBIF download, a zip with occurrence.txt)
Output (work_dir/habitats): novana_plants.csv.gz

Usage
    python build/habitats/08_novana_plants.py
"""
import csv
import gzip
import io
import json
import zipfile

from almass_flower import config


def main():
    out_path = config.require('work_dir') / 'habitats' / 'novana_plants.csv.gz'
    out_path.parent.mkdir(parents=True, exist_ok=True)
    z = zipfile.ZipFile(config.require('naturdata_dwca'))
    f = io.TextIOWrapper(z.open('occurrence.txt'), encoding='utf-8', errors='replace')
    h = f.readline().rstrip('\n').split('\t'); ix = {k: i for i, k in enumerate(h)}
    with gzip.open(out_path, 'wt', newline='') as fo:
        out = csv.writer(fo)
        out.writerow(['eventId', 'date', 'lat', 'lon', 'unc_m', 'locality', 'name', 'pins', 'cover_field'])
        n = k = 0
        for line in f:
            n += 1
            x = line.rstrip('\n').split('\t')
            if len(x) < len(h) or x[ix['phylum']] != 'Tracheophyta': continue
            dp = x[ix['dynamicProperties']]
            if '"NOVANA"' not in dp: continue
            try: dp = json.loads(dp)
            except Exception: continue
            p = str(dp.get('Pinpointnummer', '')).strip()
            pins = len([q for q in p.split(',') if q.strip()]) if p else ''
            out.writerow([x[ix['eventId']], x[ix['eventDate']][:10], x[ix['decimalLatitude']],
                          x[ix['decimalLongitude']], x[ix['coordinateUncertaintyInMeters']],
                          x[ix['verbatimLocality']], x[ix['scientificName']], pins, dp.get('Dækning', '')])
            k += 1
    print('rows read', n, 'NOVANA plant rows', k)


if __name__ == '__main__':
    main()
