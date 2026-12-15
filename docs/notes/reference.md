# Open-sky reference against measurements

Task EZ-02, December 2026. The reference flux of muoscene is GCCLY15 at sea level, which Mulder carries up to the altitude of a site. This note compares it with the open-sky spectra of CAPRICE94 at 360 m and CAPRICE97 at 1270 m, near the altitude of a site at about 1150 m, and gives the band of the test. The numbers were computed on 8 December 2026 on Windows (Python 3.13.17, Mulder 0.3.7, Calzone 1.3.1) by

```
python -m tests.validation.make_open_sky_note --figure docs/img/reference_open_sky.png
python -m pytest -m validation tests/validation/test_open_sky_measurements.py
```

The data are in `tests/validation/data/open_sky/`, the reader and the bin average in `tests/validation/open_sky.py`, the tests in `tests/validation/test_open_sky_measurements.py`.

## Result

At 1270 m the sea-level reference carried up by Mulder reproduces CAPRICE97 from 0.85 to 120 GeV/c to within −14 % to +12 % in every bin, against the model at 9° (−13 % to +9 % against the vertical): to within −4 % to +12 % from 0.85 to 7 GeV/c, while above 7 GeV/c the measurement lies 2–14 % below the model. The growth of the flux from 360 to 1270 m above 2.94 GeV/c is that of Mulder to within −3 % to +5 % in all bins but one (+10 % ± 9 % at 61.1–85.6 GeV/c); the offset above 7 GeV/c is the same at both sites and belongs to the reference at sea level, not to the carrying up. Below 0.85 GeV/c at 1270 m the measurement is 8–22 % below the model, in the two bins between the cut-off of the table and 0.85 GeV/c.

## The measurement

J. Kremer et al., Phys. Rev. Lett. 83 (1999) 4241, Table I: μ⁺ and μ⁻ in 22 momentum bins from 0.2 to 120 GeV/c, entered twice and compared (330 numbers, no difference).

| | CAPRICE94 | CAPRICE97 |
|---|---|---|
| Site | Lynn Lake, Manitoba, 56.5° N | Fort Sumner, New Mexico, 34.3° N |
| Altitude, atmospheric depth | 360 m, 1000 g/cm² | 1270 m, 886 g/cm² |
| Nominal vertical geomagnetic cut-off | 0.5 GV | 4.2 GV |
| Time | 19–20 July 1994 | spring 1997 |

Both spectra are fluxes averaged over the acceptance of the spectrometer, zenith angles from 0 to 20° with a mean of 9°, not corrected to the vertical. The errors are statistical and systematic together. The geometrical factor assumes that the intensity does not vary over the acceptance; by the authors, the variation would lower it by about 3 % from 0.2 to 1.5 GV, so the fluxes there would be about 3 % higher. This is not in the values or in the errors, and not in the ratios below.

## The model

`MulderTable(altitude_m, STANDARD_ROCK)` at 360 and 1270 m, without a date, so without a geomagnetic field. `table.differential(K, sin_elevation, 0.0)` is the open-sky dΦ/dK; per bin

  <dΦ/dp> = 1/(p_high − p_low) · ∫ dΦ/dK · p/E dp, by trapezoids over 41 points in ln p, with E = K + m.

The table has no flux below its cut-off: 0.1169 GeV (0.196 GeV/c) at 360 m and 0.3073 GeV (0.399 GeV/c) at 1270 m along the vertical, 0.1179 and 0.3106 GeV at 9°. It refuses energies below its lowest energy, the cut-off plus 10 MeV (`energy_min`, `docs/notes/flux.md`): 0.1269 and 0.3173 GeV along the vertical, 0.1279 and 0.3206 GeV at 9°. A bin whose lower edge lies below that has no number, and `model_in_bins` keeps the reason: the message of the table, which names the energy, the lowest energy of the table and the cut-off. That is the bin 0.2–0.3 GeV/c at 360 m, which starts at 0.1205 GeV, above the cut-off but below the lowest energy, and the three bins up to 0.55 GeV/c at 1270 m, at both angles; the last of them starts at 0.3081 GeV.

The model is computed along the vertical and at 9°. At 9° it is 3.6 % lower at 0.35 GeV/c, 1 % lower at 10 GeV/c and 0.4 % higher at 100 GeV/c, where the longer path in the atmosphere lets more pions decay; the measurement averages over 0–20°, so the column at 9° is the nearer comparison. The average of the model over the zenith angles of the acceptance differs from its value at the mean angle by a term of second order in the angle; the distribution of the angles is not given in the article, and this term is not computed.

## Ratios

Measured μ⁺ + μ⁻ over the model, with the error of the measurement alone; "—" where the measurement or the model has no number.

**CAPRICE94, Lynn Lake, 360 m**

| p, GeV/c | Measured μ⁺ + μ⁻, m⁻² s⁻¹ sr⁻¹ (GeV/c)⁻¹ | Ratio, vertical | Ratio, 9° | Model 9° / vertical |
|---|---|---|---|---|
| 0.2–0.3 | 25 ± 2.2 | — | — | — |
| 0.3–0.4 | 30.4 ± 1.1 | 0.705 ± 0.025 | 0.731 ± 0.026 | 0.9645 |
| 0.4–0.55 | 31.6 ± 0.64 | 0.846 ± 0.017 | 0.877 ± 0.018 | 0.9643 |
| 0.55–0.7 | 30.1 ± 0.5 | 0.914 ± 0.015 | 0.948 ± 0.016 | 0.9649 |
| 0.7–0.85 | 28.9 ± 0.5 | 0.979 ± 0.017 | 1.014 ± 0.018 | 0.9659 |
| 0.85–1 | 26.9 ± 0.42 | 1.008 ± 0.016 | 1.043 ± 0.016 | 0.9669 |
| 1–1.2 | 24 ± 0.42 | 1.004 ± 0.018 | 1.038 ± 0.018 | 0.968 |
| 1.2–1.4 | 22.1 ± 0.36 | 1.043 ± 0.017 | 1.076 ± 0.018 | 0.9692 |
| 1.4–1.6 | 18.9 ± 0.28 | 0.999 ± 0.015 | 1.030 ± 0.015 | 0.9704 |
| 1.6–2.1 | 16.4 ± 0.22 | 1.043 ± 0.014 | 1.073 ± 0.015 | 0.9722 |
| 2.1–2.94 | 11.8 ± 0.13 | 1.035 ± 0.012 | 1.061 ± 0.012 | 0.9752 |
| 2.94–4.12 | 7.5 ± 0.092 | 1.005 ± 0.012 | 1.027 ± 0.013 | 0.9787 |
| 4.12–5.5 | 4.51 ± 0.064 | 0.960 ± 0.014 | 0.977 ± 0.014 | 0.9821 |
| 5.5–7 | 2.86 ± 0.042 | 0.950 ± 0.014 | 0.964 ± 0.014 | 0.985 |
| 7–10 | 1.59 ± 0.022 | 0.926 ± 0.013 | 0.937 ± 0.013 | 0.9879 |
| 10–15.5 | 0.698 ± 0.011 | 0.931 ± 0.014 | 0.939 ± 0.014 | 0.9915 |
| 15.5–23 | 0.246 ± 0.005 | 0.858 ± 0.017 | 0.862 ± 0.018 | 0.9948 |
| 23–31.1 | 0.109 ± 0.0036 | 0.908 ± 0.030 | 0.911 ± 0.030 | 0.9972 |
| 31.1–43.6 | 0.047 ± 0.0014 | 0.910 ± 0.027 | 0.911 ± 0.027 | 0.9991 |
| 43.6–61.1 | 0.017 ± 0.00092 | 0.839 ± 0.045 | 0.838 ± 0.045 | 1.001 |
| 61.1–85.6 | 0.0066 ± 0.00042 | 0.864 ± 0.056 | 0.862 ± 0.055 | 1.003 |
| 85.6–120 | 0.0026 ± 0.00028 | 0.940 ± 0.102 | 0.936 ± 0.102 | 1.004 |

**CAPRICE97, Fort Sumner, 1270 m**

| p, GeV/c | Measured μ⁺ + μ⁻, m⁻² s⁻¹ sr⁻¹ (GeV/c)⁻¹ | Ratio, vertical | Ratio, 9° | Model 9° / vertical |
|---|---|---|---|---|
| 0.2–0.3 | 22.7 ± 1.3 | — | — | — |
| 0.3–0.4 | 32.2 ± 1.1 | — | — | — |
| 0.4–0.55 | 38.2 ± 0.78 | — | — | — |
| 0.55–0.7 | 39.8 ± 0.78 | 0.778 ± 0.015 | 0.801 ± 0.016 | 0.971 |
| 0.7–0.85 | 38 ± 0.71 | 0.915 ± 0.017 | 0.944 ± 0.018 | 0.9694 |
| 0.85–1 | 35.6 ± 0.64 | 0.998 ± 0.018 | 1.029 ± 0.019 | 0.9694 |
| 1–1.2 | 32.5 ± 0.5 | 1.054 ± 0.016 | 1.087 ± 0.017 | 0.9699 |
| 1.2–1.4 | 28.3 ± 0.42 | 1.063 ± 0.016 | 1.095 ± 0.016 | 0.9708 |
| 1.4–1.6 | 25.3 ± 0.4 | 1.085 ± 0.017 | 1.117 ± 0.018 | 0.9718 |
| 1.6–2.1 | — | — | — | 0.9734 |
| 2.1–2.94 | 12.7 ± 1.1 | 0.950 ± 0.085 | 0.974 ± 0.087 | 0.9761 |
| 2.94–4.12 | 8.66 ± 0.13 | 1.016 ± 0.015 | 1.038 ± 0.015 | 0.9796 |
| 4.12–5.5 | 5.25 ± 0.078 | 1.000 ± 0.015 | 1.017 ± 0.015 | 0.9829 |
| 5.5–7 | 3.15 ± 0.05 | 0.951 ± 0.015 | 0.965 ± 0.015 | 0.9857 |
| 7–10 | 1.8 ± 0.028 | 0.968 ± 0.015 | 0.979 ± 0.015 | 0.9886 |
| 10–15.5 | 0.734 ± 0.011 | 0.921 ± 0.014 | 0.929 ± 0.014 | 0.992 |
| 15.5–23 | 0.27 ± 0.005 | 0.900 ± 0.017 | 0.905 ± 0.017 | 0.9952 |
| 23–31.1 | 0.109 ± 0.0028 | 0.878 ± 0.023 | 0.880 ± 0.023 | 0.9976 |
| 31.1–43.6 | 0.0483 ± 0.0013 | 0.911 ± 0.024 | 0.911 ± 0.024 | 0.9994 |
| 43.6–61.1 | 0.0179 ± 0.00064 | 0.866 ± 0.031 | 0.865 ± 0.031 | 1.001 |
| 61.1–85.6 | 0.0074 ± 0.00036 | 0.955 ± 0.047 | 0.952 ± 0.046 | 1.003 |
| 85.6–120 | 0.0026 ± 0.00014 | 0.929 ± 0.051 | 0.925 ± 0.050 | 1.004 |

![CAPRICE94 and CAPRICE97 against MulderTable: spectrum times p³ and the ratio](../img/reference_open_sky.png)

## What is known about the differences

- **Near the cut-off of the table.** At both sites the model is too high in the bins just above its cut-off, and the ratio rises steeply from there: from 0.71 to 0.98 between 0.3 and 0.85 GeV/c at 360 m, from 0.78 to 1.00 between 0.55 and 1 GeV/c at 1270 m (vertical). At Lynn Lake the geomagnetic cut-off is 0.5 GV and the station is near sea level, so the deficit of 2–30 % below 0.85 GeV/c there comes from the reference at its lowest momenta, not from the field or the carrying up. Where between the formula and the cut-off of the table it arises is not separated here.
- **The geomagnetic cut-off of Fort Sumner, 4.2 GV.** Primaries below it do not reach the atmosphere, and the authors find the CAPRICE97 spectra below 1 GeV/c significantly lower than CAPRICE94 brought to the same depth, more so as the momentum decreases. The ratio of the two sites shows the same: the measured flux grows from 360 to 1270 m by a factor of 1.32 at 0.55–0.85 GeV/c, the model by 1.41–1.56, so CAPRICE97 against CAPRICE94 is 0.85 ± 0.02 and 0.94 ± 0.02 of the model there and 0.99 ± 0.02 at 0.85–1 GeV/c. The table has no field; `MulderTable` takes one with a date.
- **Solar modulation.** Low-momentum muons come from primaries of a few GV, whose intensity follows the solar cycle; both campaigns lie near the minimum of the cycle between 1994 and 1997, and the reference carries no date. Its size is not estimated here.
- **1–1.6 GeV/c at 1270 m.** CAPRICE97 lies 5–9 % above the model along the vertical (9–12 % at 9°), while CAPRICE94 is within 0–4 % in the same bins: the measured flux grows from 360 to 1270 m by 2–9 % more than the model. The authors find CAPRICE97 within 3 % of CAPRICE94 brought to 886 g/cm² above 1 GeV/c, with an attenuation length measured during the ascent of the balloon and a scaling of the fluxes that falls from 1.5 at 0.2 GeV/c to below 1.1 at 7 GeV/c; Mulder carries the reference up with its own atmosphere and decay. The cause is not established.
- **Above 7 GeV/c.** The measurement is below the model by 6–16 % at 360 m and by 3–13 % at 1270 m, and the two ratios agree with each other within their errors: CAPRICE97 against CAPRICE94 is 0.97–1.05 of the model from 7 to 61 GeV/c. The difference is between GCCLY15 and this measurement at sea level, and the carrying up keeps it.

## Two bins of CAPRICE97

- **1.6–2.1 GeV/c, no μ⁺.** Below 2 GV the CAPRICE97 analysis selected muons by the time of flight, which separates them from protons below about 1.6 GV; between 1.6 and 2.1 GV μ⁺ could not be separated from protons, and the article gives no μ⁺ there. The sum μ⁺ + μ⁻ is therefore missing, and the test skips the bin.
- **2.1–2.94 GeV/c, an error of 13 %.** Both signs have 12–13 % here, against 1.5–2.5 % in the neighbouring bins. Above 2.1 GV muons were selected by the RICH with C4F10 gas, requiring Cherenkov light; 2.1 GV is the threshold of muons in that gas. The bin begins at the threshold, where muons give little light and the efficiency of the selection changes quickly with momentum, so it is known worst there. The article does not split the error, so this is a reading of the selection, not a statement of the authors. CAPRICE94 used a solid radiator, with muons above the threshold over the whole range, and has 1.1 % in the same bin.

## The band of the test

`test_measured_over_model_lies_in_the_band_above_0_7_gev_c` holds every measured bin from 0.7 to 120 GeV/c, both sites, vertical and 9°, to 0.80 ≤ measured / model ≤ 1.15. Over these 70 ratios the values are 0.838–1.117: the band is that spread widened by about 0.04 below and 0.03 above, twice the largest error of a bin below 15 GeV/c (0.018). It describes the present agreement and does not correct anything: a change of the reference, of the atmosphere or of the transport that moves a bin at the edge of the spread by more than about 3 % fails it. The test also requires the model to have a number in every measured bin above 0.7 GeV/c. Below 0.7 GeV/c, `test_model_is_above_the_measurement_just_over_its_cut_off` requires every ratio with a number to be below 1, as in the table: 0.71–0.95 at 360 m, 0.78–0.80 at 1270 m.

## Next

The same steps for BESS (after this task is accepted): Mount Norikura, 2770 m (T. Sanuki et al., Phys. Lett. B 541 (2002) 234), and Tsukuba, sea level (S. Haino et al., Phys. Lett. B 594 (2004) 35), to follow the dependence on altitude above 1270 m. Both feed roadmap task 0.1-05b, the reference at the altitude of a site.
