# Independent check on canyon_demo

Task EZ-09, December 2026. Two programs compute the same invented scene, the example `examples/canyon_demo`: the same six detectors, the same lines of sight, the same flux. muoscene is one; the other is an independent program of the classic method, written apart from muoscene, with its own geometry, tracing, energy loss and counting. Agreement is therefore a check of both, and a disagreement points at the stage where one of them is wrong. The numbers are compared stage by stage: points and axes, path in matter, flux under a slab, tracks, the effect of an anomaly; then the choice of the flux and the altitude.

The main question: with the same flux (GCCLY15 at sea level) in both, do the tracks agree in every bin? They do: within 0.3-0.9 % per detector and 0.1-2.1 % per bin, and what is left is explained below with numbers. The second question: how the tracks and the effect of the void change with the classic flux or the group formula instead of GCCLY15.

## How it was computed

- **muoscene** from `main` on 22-23 December 2026 on Windows (Python 3.13.17, Mulder 0.3.7, Calzone 1.3.1), with two copies of the example outside the repository: at sea level (`altitude_m: 0.0`) and at 1150 m, both with `supersample: 3`, so that every bin holds the same 3 × 3 lines of sight as in the other program. The scene and the code of muoscene are unchanged.
- **The independent program**: the scene from the numbers of `site.yaml`, `detectors.yaml` and `run.yaml`; tracing by the points where a line crosses the planes of the layers, the walls and the brows and the surfaces of the bodies, so lengths are exact; three layers of soil with the wet densities 1.84, 1.955 and 2.07 g/cm³, all with the CSDA range table of standard rock of Groom et al. (2001); concrete with its own table; the energy at the surface by a pass from the detector outward, segment by segment. Tracks in a bin: T·A·ε·Σ Φ(K, θ)·(1 + tx² + ty²)⁻²·Δtx·Δty over the 3 × 3 lines of sight with tx² + ty² ≤ 1, A = 120 cm², ε = 0.9, T of each detector. Three fluxes: GCCLY15 at sea level, the classic one (CAPRICE94 × cos²θ) and the group formula (`docs/notes/classic.md`).

An inner bin lies whole inside the circle of acceptance; there are 1172 of them per detector. The edge bins are compared only in sums: the independent program counts a line of sight whole or not at all, muoscene takes the exact part of the bin inside the circle.

## Stages

| Stage | What was compared | Largest difference | Tolerance | Result |
|---|---|---|---|---|
| 1. Points and axes | E, N, z of the six detectors; axes x_d, y_d, z_d | 0 (below 10⁻⁹ m and 10⁻⁹) | 1 mm; 10⁻³ | passed |
| 2. Path in matter | opacity and length in concrete at the centres of 7584 bins, hypothesis none | 0 (below 10⁻⁶ g/cm² and 10⁻⁶ m) | 2 g/cm²; 1 cm | passed |
| 3. Flux under a slab | GCCLY15 against `MulderTable(0.0, STANDARD_ROCK)`, X = 0, 2000, 5000, 9000 g/cm², 0° and 53°, k = 1 GeV | +0.40 % (9000 g/cm², 0°) | 0.5 % | passed |
| 4. Tracks | GCCLY15, none, k = 0.2 and 1 GeV: sum per detector; ratio in every inner bin | sum +0.94 %; bins 1.001-1.021 | 1.5 %; 0.97-1.03 | passed |
| 5. Effect of an anomaly | added tracks, void against none and decompaction against none | +1.45 % (L22n, 0.2 GeV) | 3 % of the added tracks | passed |

Stage 2 holds also for the length in each body (the two layers, the void, the decompaction) and for the subtle cases: lines from a niche that cross 0.28 m of soil above its opening, and the 1934 bins of the detectors on a wall that look into the open sky over the canyon. The niche of L12n lies above L22n, between the centres of its bins; the 8 lines of stage 4 that cross it were compared apart, and the opacities agree to rounding as well. On the whole grid of stage 3 (0-12 000 g/cm², 0-65°, 0.2 and 1 GeV) the independent program is 0.0-0.44 % higher than Mulder in standard rock; at X = 0 the two fluxes agree within 0.005 %.

### What is left in stage 4

The independent program is higher in every bin, and more so under more matter (1 GeV, inner bins):

| Opacity in the bin, g/cm² | Bins | Mean ratio | Expected from stage 3 (vertical) |
|---|---|---|---|
| 0 (open sky) | 1800 | 1.0028 | 1.000 |
| below 300 | 821 | 1.0032 | 1.000-1.003 |
| 300-1000 | 292 | 1.0060 | 1.005 |
| 1000-2000 | 126 | 1.0091 | 1.011 |
| 2000-3000 | 1258 | 1.0132 | 1.014 |
| 3000-5000 | 2071 | 1.0149 | 1.018 |
| 5000-7000 | 664 | 1.0180 | 1.020 |

Three parts make it up:

1. **The material of the ground**, the largest. In muoscene the soil is a silicate loam with 15 % water, in the independent program standard rock. By `MulderTable(0.0, built.reference_material)` against `MulderTable(0.0, STANDARD_ROCK)` at the same opacity the flux in the loam is lower by 0.4 % at 500 g/cm², 1.0 % at 2000 and 1.9 % at 9000 g/cm² along the vertical; at 65° by 0.2, 0.5 and 1.4 %. The ratio by bin follows this curve; inclined lines lie a little below the vertical expectation, as the effect is smaller there.
2. **The tables of energy loss**: the range table of Groom et al. in the independent program against the transport of Mulder, 0.1-0.4 % (stage 3). It is part of the expectation in the table above.
3. **The altitude of the flux table in the open sky.** muoscene builds the flux at the altitude of the detector, 12-22 m below the site, here below sea level; the independent program takes it at sea level. In the bins that look into the open sky the ratio is 1.0018 for L12w at −12 m, 1.0028 for R22 at −17 m and 1.0034 for L22w and L22n at −22 m (1 GeV; 1.0027, 1.0039 and 1.0049 at 0.2 GeV).

## Tracks

Sums over the 1324 bins that muoscene accepts; 20 of them, slivers at the edge of the circle that none of the 3 × 3 lines of sight falls into, are in the sum of muoscene only (0.005-0.02 % of the tracks). At 0.2 GeV and 1150 m many bins have no number (the flux table there starts at 0.28 GeV along the vertical and higher at an angle), so the last column compares only the bins with a number at both altitudes: 1292 for L12n, 942 for L12w, 990 for L22n, 662 for L22w, 1280 for R12 and 400 for R22. At 0.2 GeV it is therefore not comparable between detectors, nor with the column at 1 GeV. Classic and group formula are the independent program with those fluxes, over GCCLY15.

| Threshold, GeV | Detector | muoscene, 0 m | independent, GCCLY15 | ratio | classic / GCCLY15 | group / GCCLY15 | muoscene 1150 m / 0 m |
|---|---|---|---|---|---|---|---|
| 1 | L12n | 1 568 011 | 1 581 300 | 1.0085 | 0.866 | 1.146 | 1.129 |
| 1 | L12w | 1 863 887 | 1 875 729 | 1.0064 | 0.904 | 1.161 | 1.151 |
| 1 | L22n | 1 971 388 | 1 984 285 | 1.0065 | 0.947 | 1.186 | 1.163 |
| 1 | L22w | 2 318 080 | 2 330 121 | 1.0052 | 0.972 | 1.193 | 1.180 |
| 1 | R12 | 1 533 649 | 1 545 783 | 1.0079 | 0.870 | 1.146 | 1.130 |
| 1 | R22 | 4 123 538 | 4 136 473 | 1.0031 | 0.974 | 1.215 | 1.197 |
| 0.2 | L12n | 1 963 555 | 1 982 022 | 1.0094 | 0.905 | 1.142 | 1.168 |
| 0.2 | L12w | 2 387 022 | 2 404 282 | 1.0072 | 0.937 | 1.101 | 1.105 |
| 0.2 | L22n | 2 526 997 | 2 545 958 | 1.0075 | 1.001 | 1.140 | 1.202 |
| 0.2 | L22w | 3 017 183 | 3 036 788 | 1.0065 | 1.016 | 1.092 | 1.082 |
| 0.2 | R12 | 1 922 707 | 1 939 342 | 1.0087 | 0.909 | 1.139 | 1.169 |
| 0.2 | R22 | 5 322 004 | 5 344 623 | 1.0043 | 1.041 | 1.103 | 1.123 |

## Anomalies

The void for the four detectors on the left bank, the decompaction for R12; added tracks over the 60 days of exposure, the largest change in one bin, and √(Σ ΔN² / N) over the bins, N the tracks without the anomaly. R22 sees the void through 6 bins only (13.5 added tracks at 1 GeV) and is left out.

**k ≥ 1 GeV**

| Detector | Anomaly | Source | Added tracks | Largest change in a bin | √(Σ ΔN² / N) |
|---|---|---|---|---|---|
| L12n | void | muoscene, 0 m | 1 706.3 | 119.4 | 11.99 |
| L12n | void | independent, GCCLY15 | 1 708.1 | 119.6 | 11.94 |
| L12n | void | independent, classic | 1 219.3 | 100.7 | 10.74 |
| L12n | void | independent, group formula | 2 039.3 | 142.9 | 13.75 |
| L12n | void | muoscene, 1150 m | 1 950.0 | 136.5 | 13.12 |
| L12w | void | muoscene, 0 m | 1 412.7 | 102.4 | 10.75 |
| L12w | void | independent, GCCLY15 | 1 414.4 | 102.5 | 10.70 |
| L12w | void | independent, classic | 897.9 | 69.8 | 8.73 |
| L12w | void | independent, group formula | 1 686.9 | 122.4 | 12.33 |
| L12w | void | muoscene, 1150 m | 1 613.6 | 117.1 | 11.76 |
| L22n | void | muoscene, 0 m | 325.2 | 82.3 | 4.82 |
| L22n | void | independent, GCCLY15 | 328.9 | 83.2 | 4.83 |
| L22n | void | independent, classic | 274.8 | 76.6 | 4.53 |
| L22n | void | independent, group formula | 366.0 | 92.5 | 5.22 |
| L22n | void | muoscene, 1150 m | 356.6 | 90.3 | 5.13 |
| L22w | void | muoscene, 0 m | 316.4 | 85.4 | 4.68 |
| L22w | void | independent, GCCLY15 | 320.1 | 86.4 | 4.69 |
| L22w | void | independent, classic | 256.1 | 77.7 | 4.21 |
| L22w | void | independent, group formula | 356.0 | 96.2 | 5.07 |
| L22w | void | muoscene, 1150 m | 347.1 | 93.7 | 4.98 |
| R12 | decompaction | muoscene, 0 m | 1 047.2 | 43.8 | 5.18 |
| R12 | decompaction | independent, GCCLY15 | 1 049.8 | 43.9 | 5.16 |
| R12 | decompaction | independent, classic | 755.1 | 39.9 | 4.44 |
| R12 | decompaction | independent, group formula | 1 229.0 | 51.6 | 5.83 |
| R12 | decompaction | muoscene, 1150 m | 1 186.0 | 49.6 | 5.63 |

**k ≥ 0.2 GeV**

| Detector | Anomaly | Source | Added tracks | Largest change in a bin | √(Σ ΔN² / N) |
|---|---|---|---|---|---|
| L12n | void | muoscene, 0 m | 2 101.1 | 148.7 | 13.76 |
| L12n | void | independent, GCCLY15 | 2 108.3 | 149.3 | 13.72 |
| L12n | void | independent, classic | 1 681.9 | 114.4 | 13.81 |
| L12n | void | independent, group formula | 2 580.4 | 183.0 | 16.08 |
| L12n | void | muoscene, 1150 m | 2 427.4 | 172.0 | 15.18 |
| L12w | void | muoscene, 0 m | 1 725.8 | 126.3 | 12.27 |
| L12w | void | independent, GCCLY15 | 1 731.4 | 126.8 | 12.23 |
| L12w | void | independent, classic | 1 375.5 | 103.1 | 12.62 |
| L12w | void | independent, group formula | 2 116.5 | 155.2 | 14.34 |
| L12w | void | muoscene, 1150 m | 1 991.9 | 146.0 | 13.52 |
| L22n | void | muoscene, 0 m | 396.0 | 100.1 | 5.49 |
| L22n | void | independent, GCCLY15 | 401.7 | 101.5 | 5.51 |
| L22n | void | independent, classic | 421.7 | 106.7 | 6.22 |
| L22n | void | independent, group formula | 452.1 | 114.2 | 6.00 |
| L22n | void | muoscene, 1150 m | 437.0 | 110.5 | 5.86 |
| L22w | void | muoscene, 0 m | 384.9 | 104.1 | 5.32 |
| L22w | void | independent, GCCLY15 | 390.4 | 105.6 | 5.35 |
| L22w | void | independent, classic | 410.7 | 108.3 | 6.10 |
| L22w | void | independent, group formula | 439.1 | 119.0 | 5.82 |
| L22w | void | muoscene, 1150 m | 424.8 | 115.0 | 5.69 |
| R12 | decompaction | muoscene, 0 m | 1 295.9 | 54.9 | 5.96 |
| R12 | decompaction | independent, GCCLY15 | 1 301.8 | 55.2 | 5.95 |
| R12 | decompaction | independent, classic | 1 062.5 | 47.2 | 5.97 |
| R12 | decompaction | independent, group formula | 1 557.7 | 66.2 | 6.82 |
| R12 | decompaction | muoscene, 1150 m | 1 482.5 | 62.8 | 6.52 |

## Figures

![Ratio of the independent program to muoscene by bin, GCCLY15, 1 GeV, no anomaly](../img/independent_ratio_maps.png)

Figure 1. Independent program over muoscene in every inner bin, GCCLY15, k ≥ 1 GeV, no anomaly; one scale, 0.95-1.05. The steps follow the layers and the walls: open sky and thin soil near 1.002-1.005, the deep layers up to 1.019; the light stripes in the upper half are the piers, where the lines cross concrete.

![Classic flux and group formula over GCCLY15 against the zenith angle, L12n and R22](../img/independent_methods_zenith.png)

Figure 2. Tracks in a bin with the classic flux and with the group formula, over GCCLY15, against the zenith angle of the bin centre, L12n (in a niche, tilted 20°) and R22 (on a wall, tilted 30°); 1 GeV, no anomaly.

## Conclusions

With the same flux the two programs agree: the points, the axes and the paths to rounding, the flux under a slab within 0.44 %, the tracks within 0.94 % per detector and 2.1 % per bin, the effect of the anomalies within 1.5 %. What is left is explained: the ground is loam in muoscene and standard rock in the independent program (up to 2 % under 9000 g/cm²), the tables of energy loss differ by up to 0.4 %, and muoscene takes the flux at the altitude of the detector, 0.2-0.5 % in the open sky for 12-22 m. The geometry, the tilt of the films, the solid angles and the normalisation of the tracks are the same in both. This is a calculation against a calculation: the flux at sea level is GCCLY15 in both on purpose, so the check says nothing about GCCLY15 itself, which is compared with measurements in `docs/notes/reference.md`.

The choice of the flux matters more than either program. The classic flux gives 0.87-0.97 of the tracks of GCCLY15 at 1 GeV and only 0.64-0.84 of the added tracks of the void and the decompaction (R22 apart: 0.40, of 13.5 added tracks): cos²θ makes the inclined lines too weak, and the anomalies are seen at an angle (figure 2: down to 0.22 at 73° for R22, 0.33 at 63° for L12n). The group formula gives 1.15-1.22 of the tracks and 1.11-1.19 of the effect (R22: 1.36); it is above GCCLY15 at sea level by about as much as muoscene at 1150 m is above muoscene at 0 m (1.13-1.20 of the tracks, 1.10-1.14 of the effect, R22 1.18). The significance √(Σ ΔN² / N) of the void for L12n at 1 GeV is 11.9-12.0 with GCCLY15 in both programs, 10.7 with the classic flux, 13.8 with the group formula and 13.1 by muoscene at 1150 m.

**The step of the group formula at 75°** is not in the field of view of R22. R22 is tilted 30° with a cone of 45°: its lines of sight reach 74.82° and the centres of its bins 73.1°, so the branch from 75° never enters; the ratio in figure 2 falls smoothly to the edge of the cone.

## Reproduce

The muoscene side: `muoscene check` and `muoscene plan` in the two copies of the example; the points, axes and paths at the centres of the bins from `pipeline.build`, `site.scan` and `PathTable`, the flux under a slab from `MulderTable.integral`, the tracks from the maps by `expected_counts`. The numbers by bin of both programs, the scripts that read them and the script of the figures are kept with the independent program, outside the repository.
