---
title: "Final project sample: row-by-row maize stand assessment from a drone photo"
subtitle: "SCSC 689"
---

**Images.** One stock internet photo, *Dülmen, Kirchspiel, Börnste, Felder -- 2024 -- 0091.jpg* by Dietmar Rabich, Wikimedia Commons, **CC BY-SA 4.0**. It is a nadir (straight-down) drone photo of a maize field, included in `original_images/` (3840 px wide, analysed at half size, 1920 × 1440 px).

## Objective

Assess a maize stand row by row from a drone photo: how much ground the crop covers, how wide the canopy is in each row, whether rows have gaps, and how many plants there are per hectare (from the in-row plant spacing). Uneven rows point to problems with planting, emergence or soil, and drone images measure them much faster than walking the field.

## Pipeline

Excess-green colour index → Gaussian smoothing (sigma 1.5 px) → Otsu threshold → removal of specks → row direction and row positions (Fourier transform of the profiles across the image) → for each complete row: canopy cover, median green canopy width, gaps ≥ 30 cm, and plant spacing from the autocorrelation of the green signal along the row.

The scale was not measured. It assumes **0.75 m maize rows** (standard in Germany, where the photo was taken), giving 4.2 mm per pixel. Lengths in metres depend on this assumption; percentages and the coefficient of variation (CV) do not.

## Results (`code/stand_uniformity.py`; tables in `summary.csv` and `per_row.csv`)

| Measure | Result |
|---|---|
| Rows detected | 8 (7 complete; the top row is cut by the image edge) |
| Row spacing | 180 px (167–191 px between neighbouring rows, no trend) |
| Green cover of the field | 35% |
| Green canopy width per row | 0.18–0.40 m, mean 0.26 m (CV 26%) |
| Row length occupied by canopy | 99% (CV 2%) |
| Gaps ≥ 0.30 m | 1 in 56 m of row |
| In-row plant spacing / plants per ha | **not determinable** (see below) |

![Stock image, detected canopy and rows, and canopy width per row](figures/cornfield_stand_map.png){width=100%}

**Interpretation.**

- **Uniform emergence:** the stand has emerged evenly, with canopy along 99% of every row and only one gap of 30 cm or more in 56 m of row.
- **Uneven growth between rows:** canopy width rises steadily from 0.18 m in the upper rows to 0.40 m in the lowest row (CV 26%). Row spacing shows no trend, so this is not caused by a tilted camera. It reflects real differences in plant size across the field, or lighting: shaded leaves are darker and can fall below the threshold.

![Green signal along one row and its autocorrelation: no repeat distance in the plausible 8–40 cm range](figures/plant_spacing_autocorrelation.png){width=95%}

**Plant spacing could not be measured.** At this growth stage the leaves of neighbouring plants overlap along the row. The green signal along a row shows no repeat distance in the plausible 8–40 cm range: the autocorrelation simply decreases. The code therefore reports "not found" rather than a number. Counting plants would need images from an earlier growth stage (2–4 leaves), when single plants are still separate.

## Limitations

- The scale rests on an assumed row spacing. A ground marker of known size (Week 10) would make it a measurement.
- A single photo was analysed. A mosaic of overlapping photos (Week 9) would cover a whole field, and repeated flights would show growth over time.
- Green canopy width undercounts leaves that are in shade or seen edge-on.
