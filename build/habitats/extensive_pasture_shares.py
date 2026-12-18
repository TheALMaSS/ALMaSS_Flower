"""
Shares of the extensive-pasture curve 82 (used as constants W82 in step 13): the share of Danish low-yield permanent
grass (LPIS 2024 crop codes 250, 251, 318, 321, 322, 337; ALMaSS 26/515) that lies in each protected nature type of
section 3 of the Nature Protection Act (BES_NATURTYPER: 1 meadow, 2 heath, 3 bog/fen, 4 dry grassland, 5 salt
meadow), and the share outside them (which takes the permanent pasture curve 73).

Result used in step 13: meadow 15.8 %, heath 15.0 %, bog/fen 8.0 %, dry grassland 6.3 %, salt meadow 8.4 %, outside
46.5 % (737.9 km2 of low-yield grass). Printed only; not a step of the build chain. Needs geopandas and fiona.

Inputs (config keys): lpis_fields (Danish field map 'Marker' 2024, GeoPackage or shapefile with the crop code column
    Afgkode), protected_nature (file geodatabase of the section-3 protected nature types with layer BES_NATURTYPER and
    column Natyp_kode)

Usage
    python build/habitats/extensive_pasture_shares.py
"""
import fiona
import geopandas as gpd
import pandas as pd

from almass_flower import config


def main():
    mk, bes = str(config.require('lpis_fields')), str(config.require('protected_nature'))
    lay = fiona.listlayers(mk)[0]
    cols = [c for c in fiona.open(mk, layer=lay).schema['properties']]
    code = [c for c in cols if c.lower() in ('afgkode', 'afgroedekode', 'afg_kode')][0]
    m = gpd.read_file(mk, layer=lay, columns=[code])
    m = m[pd.to_numeric(m[code], errors='coerce').isin([250, 251, 318, 321, 322, 337])].to_crs(25832)
    m['geometry'] = m.geometry.buffer(0)
    b = gpd.read_file(bes, layer='BES_NATURTYPER')[['Natyp_kode', 'geometry']]
    b = b[b.Natyp_kode.isin([1, 2, 3, 4, 5])].to_crs(25832)
    b['geometry'] = b.geometry.buffer(0)
    tot = m.area.sum()
    o = gpd.overlay(m[['geometry']], b, how='intersection', keep_geom_type=True)
    s = o.assign(a=o.area).groupby('Natyp_kode').a.sum()
    print('low-yield grass km2', round(tot / 1e6, 1))
    print((100 * s / tot).round(1).rename({1: 'meadow', 2: 'heath', 3: 'bog/fen', 4: 'dry grassland',
                                          5: 'salt meadow'}).to_string())
    print('outside protected nature %', round(100 * (1 - s.sum() / tot), 1))


if __name__ == '__main__':
    main()
