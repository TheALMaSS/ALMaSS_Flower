# Model description

The flower resource model gives ALMaSS daily floral resources for every habitat polygon and every field. The full
description, evaluation and application to Danish landscapes are in the preprint (`papers/preprint/`); this page
summarises how the parts fit together.

## Habitats: precomputed daily tables

For each landscape, `almass_flower.generator` writes one table: habitat curve × weather day, with nectar, sugar and
pollen per m², three pollen quality scores and open floral units per m².

1. **Flowering windows.** Each species has a start model and an end (duration) model, chosen per species from several
   families (thermal time, climate regression, elastic net, LSTM, bounded and fallback models; `phenology/`). The
   models are evaluated on the landscape's own weather for every year, so windows move with the weather. Species
   without a model use a congener's model or, for garden taxa, a species with the same flowering months. Danish
   corrections (`data/phenology/window_rules.csv`) set minimum lengths and fix a few starts and durations against
   Danish records.
2. **Amounts.** Each species' season total of nectar, sugar and pollen per floral unit
   (`data/production/species_production.csv`) is spread over its window by a beta(2.61, 2.61) curve.
3. **Habitats.** The species are stacked with their floral units per m² of habitat
   (`data/habitats/habitat_stacks_DK.csv`): FRC habitat compositions adapted to Danish habitat types, NOVANA plots for
   protected nature, garden and park counts with urban nectar values, and dedicated curves for forest by leaf type,
   hedges, copses, scrub, woodland margins, single trees, riverside strips, set-aside and clover-grass leys.
4. **Pollen quality.** Pollen-weighted mean preference score (0-3) of the species in flower, per bee.
5. **Open flowers.** Floral units opened per day (the same beta curve) stay open for the species' flower longevity
   (`data/longevity/flower_longevity.csv`).

ALMaSS serves each habitat polygon its curve's value of the day, multiplied by a cutting and grazing factor.

## Crops: flowering inside ALMaSS

Crops flower inside the simulation, because their flowering depends on sowing dates, development and management. Crop
curves (`data/crops/DK_crop_pn_curves.csv`) give per-flower amounts, flowers per m² per season and the development
degree-days at BBCH 60, 65 and 69; the season total is spread over BBCH 60-69 in proportion to daily degree-days.
Clover-grass leys, set-aside and sown flower set-aside use habitat curves (`DK_crop_pn_mapping.csv`). Cuts remove
flowers until a regrowth delay has passed; grazing multiplies flowers by 0.8; harvest and ploughing clear them.

## Weather

ALMaSS weather files are hourly ERA5-Land series at the land point nearest each landscape centre (`build/weather/`);
the habitat table uses the same 10-year weather block and day index as ALMaSS.
