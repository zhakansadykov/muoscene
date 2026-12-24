# Classic calculation against MulderTable on slabs

Task EZ-03, December 2026. The group computes the flux under rock by the classic method: a threshold from a range table, then the measured spectrum at sea level above it, times cos²θ. muoscene computes it with `MulderTable`: the reference flux carried up to the altitude and through the rock with the energy losses of the material. This note compares the two on uniform slabs of standard rock, without a scene, and gives the band of the test. The numbers were computed on 22 December 2026 on Windows (Python 3.13.17, Mulder 0.3.7, Calzone 1.3.1) by

```
python -m tests.validation.make_classic_note
python examples/paper/fig_classic_vs_mulder.py docs/img/classic_vs_mulder.png
python examples/paper/fig_classic_by_angle.py docs/img/classic_by_angle.png
python -m pytest -m validation tests/validation/test_classic.py
```

The functions are in `tests/validation/classic.py`, the range tables in `tests/validation/data/pdg/`, the spectra in `tests/validation/data/open_sky/` (`docs/notes/reference.md`), the tests in `tests/validation/test_classic.py`.

## Result

Along the vertical the two calculations agree at sea level within −4 % to +1 % up to 5400 g/cm² of standard rock; the classic one falls to 0.79 at 20 000 g/cm², of which 13-14 % is the flux above 120 GeV/c that the measured spectrum does not have. Away from the vertical the classic calculation is too low, the more so the larger the zenith angle and the opacity: at sea level 0.77-0.93 at 30°, 0.42-0.84 at 45-56° and 0.19-0.64 at 75° up to 5400 g/cm², and down to 0.06 at 75° under 20 000 g/cm². The cause is cos²θ: under rock the flux falls with the zenith angle far slower than that. Taking the sea-level spectrum at 1150 m, as the group does, lowers the classic calculation by another 11-13 % at 1000 g/cm² and 2 % at 20 000 g/cm². The formula of the group, the second classic method, takes the angle into the spectrum itself and stays within 0.87-1.27 of MulderTable at sea level and 0.83-1.07 at 1150 m below 75°; at 75°, where its other branch takes over, it drops to 0.66-0.83, and it goes on falling with the angle, to 0.27-0.64 at 84°.

## The two calculations

- **Classic** (`classic.classic_integral`). The kinetic energy at the surface K solves R(K) = R(k) + X, with R the CSDA range of the PDG muon table of standard rock (`read_pdg_range_table`, `threshold_gev`: log-log interpolation) and k the threshold at the detector. The measured μ⁺ + μ⁻ along the vertical (CAPRICE94 at 360 m or CAPRICE97 at 1270 m) is summed above the momentum of K, the first bin cut there, and multiplied by cos²θ. A threshold beyond the last bin, 120 GeV/c, or a bin without a measurement above the threshold is refused. The classic integral does not depend on the altitude of the site.
- **Full** (`MulderTable(altitude_m, STANDARD_ROCK).integral(EnergyResponse.threshold(k), cos θ, X)`): the reference flux GCCLY15 at sea level carried up to the altitude by Mulder, then through X g/cm² of standard rock along the line of sight, integrated above k at the detector.

The grid: altitudes 0 and 1150 m, zenith angles 0°, 30°, 45°, 56°, 65°, 75°, opacities 1000, 2000, 5400, 10 000, 20 000 g/cm² along the line of sight, thresholds k = 0.2 and 1 GeV. Each spectrum meets the model at both altitudes; the main pair is CAPRICE94, the spectrum nearest to sea level, at 0 and 1150 m. CAPRICE97 has no μ⁺ at 1.6-2.1 GeV/c; the lowest threshold of the grid is 2.11 GeV/c, so every classic integral of the grid has a number.

Thresholds at the surface:

| X, g/cm² | k at the detector, GeV | K at the surface, GeV | p at the surface, GeV/c |
|---|---|---|---|
| 1000 | 0.2 | 2.01 | 2.113 |
| 1000 | 1 | 2.91 | 3.013 |
| 2000 | 0.2 | 3.997 | 4.101 |
| 2000 | 1 | 4.943 | 5.047 |
| 5400 | 0.2 | 11.26 | 11.36 |
| 5400 | 1 | 12.28 | 12.38 |
| 10000 | 0.2 | 21.7 | 21.8 |
| 10000 | 1 | 22.77 | 22.87 |
| 20000 | 0.2 | 45.75 | 45.86 |
| 20000 | 1 | 46.89 | 47 |

The kinetic energy and the momentum at the surface differ by 5 % at 1000 g/cm² and by 0.2 % at 20 000 g/cm²; whichever of them a formula takes matters only at the smallest opacities.

## Ratios

Classic over MulderTable.

**CAPRICE94, MulderTable at 0 m (the main comparison)**

| X, g/cm² | k, GeV | 0° | 30° | 45° | 56° | 65° | 75° |
|---|---|---|---|---|---|---|---|
| 1000 | 0.2 | 1.012 | 0.930 | 0.842 | 0.772 | 0.715 | 0.639 |
| 1000 | 1 | 0.989 | 0.883 | 0.771 | 0.680 | 0.606 | 0.517 |
| 2000 | 0.2 | 0.963 | 0.837 | 0.706 | 0.599 | 0.514 | 0.416 |
| 2000 | 1 | 0.966 | 0.825 | 0.678 | 0.560 | 0.466 | 0.363 |
| 5400 | 0.2 | 0.961 | 0.767 | 0.572 | 0.422 | 0.308 | 0.198 |
| 5400 | 1 | 0.974 | 0.772 | 0.570 | 0.415 | 0.299 | 0.188 |
| 10000 | 0.2 | 0.916 | 0.698 | 0.486 | 0.329 | 0.216 | 0.116 |
| 10000 | 1 | 0.880 | 0.669 | 0.464 | 0.312 | 0.204 | 0.108 |
| 20000 | 0.2 | 0.786 | 0.574 | 0.374 | 0.234 | 0.138 | 0.061 |
| 20000 | 1 | 0.793 | 0.578 | 0.376 | 0.234 | 0.138 | 0.060 |

**CAPRICE94, MulderTable at 1150 m**

| X, g/cm² | k, GeV | 0° | 30° | 45° | 56° | 65° | 75° |
|---|---|---|---|---|---|---|---|
| 1000 | 0.2 | 0.883 | 0.805 | 0.723 | 0.657 | 0.602 | 0.526 |
| 1000 | 1 | 0.879 | 0.779 | 0.674 | 0.589 | 0.520 | 0.435 |
| 2000 | 0.2 | 0.870 | 0.751 | 0.627 | 0.527 | 0.447 | 0.356 |
| 2000 | 1 | 0.882 | 0.748 | 0.609 | 0.498 | 0.410 | 0.313 |
| 5400 | 0.2 | 0.909 | 0.721 | 0.533 | 0.389 | 0.281 | 0.177 |
| 5400 | 1 | 0.924 | 0.729 | 0.533 | 0.385 | 0.274 | 0.168 |
| 10000 | 0.2 | 0.884 | 0.671 | 0.464 | 0.312 | 0.203 | 0.107 |
| 10000 | 1 | 0.851 | 0.644 | 0.444 | 0.296 | 0.191 | 0.099 |
| 20000 | 0.2 | 0.770 | 0.561 | 0.364 | 0.226 | 0.133 | 0.058 |
| 20000 | 1 | 0.778 | 0.566 | 0.367 | 0.227 | 0.133 | 0.057 |

**CAPRICE97, MulderTable at 0 m**

| X, g/cm² | k, GeV | 0° | 30° | 45° | 56° | 65° | 75° |
|---|---|---|---|---|---|---|---|
| 1000 | 0.2 | 1.125 | 1.033 | 0.936 | 0.858 | 0.795 | 0.710 |
| 1000 | 1 | 1.109 | 0.990 | 0.865 | 0.763 | 0.680 | 0.580 |
| 2000 | 0.2 | 1.069 | 0.929 | 0.783 | 0.665 | 0.570 | 0.462 |
| 2000 | 1 | 1.060 | 0.905 | 0.744 | 0.615 | 0.512 | 0.399 |
| 5400 | 0.2 | 1.015 | 0.810 | 0.604 | 0.445 | 0.325 | 0.209 |
| 5400 | 1 | 1.029 | 0.816 | 0.602 | 0.439 | 0.316 | 0.198 |
| 10000 | 0.2 | 0.947 | 0.722 | 0.503 | 0.340 | 0.224 | 0.120 |
| 10000 | 1 | 0.904 | 0.687 | 0.476 | 0.321 | 0.209 | 0.111 |
| 20000 | 0.2 | 0.837 | 0.611 | 0.399 | 0.249 | 0.147 | 0.065 |
| 20000 | 1 | 0.845 | 0.617 | 0.401 | 0.250 | 0.147 | 0.064 |

**CAPRICE97, MulderTable at 1150 m**

| X, g/cm² | k, GeV | 0° | 30° | 45° | 56° | 65° | 75° |
|---|---|---|---|---|---|---|---|
| 1000 | 0.2 | 0.981 | 0.895 | 0.804 | 0.730 | 0.669 | 0.585 |
| 1000 | 1 | 0.986 | 0.874 | 0.756 | 0.661 | 0.583 | 0.488 |
| 2000 | 0.2 | 0.965 | 0.834 | 0.696 | 0.585 | 0.496 | 0.395 |
| 2000 | 1 | 0.968 | 0.821 | 0.668 | 0.546 | 0.450 | 0.344 |
| 5400 | 0.2 | 0.960 | 0.762 | 0.563 | 0.411 | 0.297 | 0.187 |
| 5400 | 1 | 0.976 | 0.770 | 0.564 | 0.407 | 0.290 | 0.178 |
| 10000 | 0.2 | 0.915 | 0.695 | 0.480 | 0.323 | 0.210 | 0.110 |
| 10000 | 1 | 0.874 | 0.662 | 0.455 | 0.304 | 0.197 | 0.102 |
| 20000 | 0.2 | 0.821 | 0.598 | 0.388 | 0.241 | 0.141 | 0.061 |
| 20000 | 1 | 0.829 | 0.603 | 0.391 | 0.242 | 0.142 | 0.061 |

![Classic over MulderTable against the opacity of standard rock, one curve per zenith angle](../img/classic_vs_mulder.png)

## Why they differ

- **cos²θ.** Under rock the flux falls with the zenith angle far slower than cos²θ, and above some tens of GeV it hardly falls at all: the muons of inclined directions come from pions that decayed higher in a thinner atmosphere. By MulderTable at sea level the flux at 75° is 0.106 of the vertical under 1000 g/cm² (k = 0.2 GeV) and 0.87 under 20 000 g/cm²; cos²75° is 0.067 at every opacity. The classic calculation takes the shape of the spectrum at the vertical and scales it, so its error grows with the threshold, that is with the opacity, and with the angle.
- **The last bin of the measurement, 120 GeV/c.** The classic integral has no flux above it. By MulderTable the open-sky flux above 120 GeV/c is 0.2-0.4 % of that above the threshold along the vertical at 1000-2000 g/cm² and up to 4 % at 75°; 1-6 % at 5400, 3-10 % at 10 000 and 13-23 % at 20 000 g/cm², the larger values at the larger angles (tables below). Along the vertical at sea level and 20 000 g/cm² that is 13 % (k = 0.2 GeV): with it the ratio would be 0.91 instead of 0.79.
- **The spectrum.** Above 15 GeV/c CAPRICE94 is 6-16 % below the reference GCCLY15 (`docs/notes/reference.md`); that is the rest of the fall along the vertical at the largest opacities. At the smallest opacities, where the threshold is 2-5 GeV/c, the two spectra agree within a few per cent and so do the two calculations: 0.96-1.01 at 1000-2000 g/cm².
- **The altitude.** The classic calculation has none. Carried up from 0 to 1150 m, MulderTable gains 12-15 % under 1000 g/cm², 10-11 % under 2000, 5-6 % under 5400 and 2 % under 20 000 g/cm² along the vertical; the classic calculation with the same spectrum is lower by that much at 1150 m. CAPRICE97, measured at 1270 m, gives 3-12 % more than CAPRICE94 along the vertical and lies within −4 % to −1 % of MulderTable at 1150 m up to 5400 g/cm².

Open-sky flux above 120 GeV/c, share of the open-sky flux above the threshold K at the surface, by MulderTable:

**0 m**

| X, g/cm² | k, GeV | 0° | 30° | 45° | 56° | 65° | 75° |
|---|---|---|---|---|---|---|---|
| 1000 | 0.2 | 0.002 | 0.003 | 0.004 | 0.007 | 0.011 | 0.029 |
| 1000 | 1 | 0.003 | 0.003 | 0.005 | 0.008 | 0.013 | 0.031 |
| 2000 | 0.2 | 0.004 | 0.004 | 0.006 | 0.009 | 0.015 | 0.034 |
| 2000 | 1 | 0.004 | 0.005 | 0.007 | 0.011 | 0.017 | 0.036 |
| 5400 | 0.2 | 0.012 | 0.014 | 0.017 | 0.022 | 0.030 | 0.055 |
| 5400 | 1 | 0.014 | 0.016 | 0.019 | 0.024 | 0.033 | 0.058 |
| 10000 | 0.2 | 0.034 | 0.037 | 0.043 | 0.050 | 0.062 | 0.093 |
| 10000 | 1 | 0.037 | 0.040 | 0.046 | 0.054 | 0.066 | 0.098 |
| 20000 | 0.2 | 0.133 | 0.139 | 0.149 | 0.161 | 0.180 | 0.222 |
| 20000 | 1 | 0.140 | 0.146 | 0.155 | 0.168 | 0.187 | 0.229 |

**1150 m**

| X, g/cm² | k, GeV | 0° | 30° | 45° | 56° | 65° | 75° |
|---|---|---|---|---|---|---|---|
| 1000 | 0.2 | 0.002 | 0.002 | 0.004 | 0.006 | 0.010 | 0.024 |
| 1000 | 1 | 0.002 | 0.003 | 0.004 | 0.007 | 0.011 | 0.027 |
| 2000 | 0.2 | 0.003 | 0.004 | 0.006 | 0.008 | 0.013 | 0.030 |
| 2000 | 1 | 0.004 | 0.005 | 0.007 | 0.009 | 0.015 | 0.032 |
| 5400 | 0.2 | 0.012 | 0.013 | 0.016 | 0.021 | 0.028 | 0.050 |
| 5400 | 1 | 0.013 | 0.015 | 0.018 | 0.023 | 0.031 | 0.054 |
| 10000 | 0.2 | 0.033 | 0.036 | 0.041 | 0.048 | 0.059 | 0.088 |
| 10000 | 1 | 0.036 | 0.039 | 0.044 | 0.052 | 0.063 | 0.093 |
| 20000 | 0.2 | 0.132 | 0.137 | 0.147 | 0.159 | 0.177 | 0.216 |
| 20000 | 1 | 0.138 | 0.144 | 0.153 | 0.166 | 0.184 | 0.224 |

## The formula of the group

The second classic method is the function Formula of N. I. Starkov (`classic.group_intensity`): below 75° the parametrization of D. Reyna, arXiv:hep-ph/0604145 (2006), I = c₁·cos³θ·x^−(c₂ + c₃ lg x + c₄ lg²x + c₅ lg³x) with x = E·cosθ; from 75° the form of P. Shukla and S. Sankrith, Int. J. Mod. Phys. A 33 (2018) 1850175, I = I₀·(E₁ + E)^−n·(1 + E/ε)^−1·D(θ)^−(n−1), with I₀ = 6.52, E₁ = 23.78 GeV, ε = 2000 GeV, n = 3, R/d = 174 as in the function. E₁, ε and n are those of the article, its fit at 75° above 1 GeV, and R/d that of its fit of the zenith angle; I₀ is not: the article has the product I₀·N, N = (n − 1)·(E₁ + E_c)^(n−1) with E_c the lowest energy of the fit, in its place. E is the kinetic energy at the surface; above 10 GeV energy and momentum practically coincide (N. I. Starkov, December 2026). `classic.group_integral` integrates it from the threshold K of the table above to 10⁶ GeV, by trapezoids in ln E (within 10⁻⁵ of `scipy.integrate.quad`). The angle enters through the formula, not through cos²θ. Against 121 values of the function Formula itself (1-2000 GeV, 0-89°) the formula here agrees within 7·10⁻⁵: the function takes π as 3.1416. This check was made outside the repository.

Formula of the group over MulderTable:

**MulderTable at 0 m**

| X, g/cm² | k, GeV | 0° | 30° | 45° | 56° | 65° | 75° |
|---|---|---|---|---|---|---|---|
| 1000 | 0.2 | 1.193 | 1.201 | 1.220 | 1.245 | 1.272 | 0.801 |
| 1000 | 1 | 1.167 | 1.173 | 1.189 | 1.216 | 1.251 | 0.804 |
| 2000 | 0.2 | 1.142 | 1.143 | 1.154 | 1.179 | 1.216 | 0.808 |
| 2000 | 1 | 1.124 | 1.121 | 1.128 | 1.149 | 1.184 | 0.810 |
| 5400 | 0.2 | 1.069 | 1.051 | 1.034 | 1.030 | 1.042 | 0.820 |
| 5400 | 1 | 1.065 | 1.044 | 1.026 | 1.018 | 1.027 | 0.821 |
| 10000 | 0.2 | 1.045 | 1.015 | 0.982 | 0.956 | 0.942 | 0.825 |
| 10000 | 1 | 1.044 | 1.013 | 0.979 | 0.952 | 0.936 | 0.825 |
| 20000 | 0.2 | 1.047 | 1.005 | 0.955 | 0.908 | 0.868 | 0.822 |
| 20000 | 1 | 1.047 | 1.005 | 0.954 | 0.907 | 0.867 | 0.822 |

**MulderTable at 1150 m**

| X, g/cm² | k, GeV | 0° | 30° | 45° | 56° | 65° | 75° |
|---|---|---|---|---|---|---|---|
| 1000 | 0.2 | 1.040 | 1.041 | 1.047 | 1.059 | 1.071 | 0.660 |
| 1000 | 1 | 1.037 | 1.035 | 1.040 | 1.053 | 1.072 | 0.676 |
| 2000 | 0.2 | 1.032 | 1.025 | 1.026 | 1.037 | 1.057 | 0.690 |
| 2000 | 1 | 1.026 | 1.016 | 1.013 | 1.021 | 1.040 | 0.699 |
| 5400 | 0.2 | 1.011 | 0.988 | 0.965 | 0.951 | 0.950 | 0.734 |
| 5400 | 1 | 1.010 | 0.985 | 0.960 | 0.944 | 0.940 | 0.737 |
| 10000 | 0.2 | 1.009 | 0.976 | 0.938 | 0.907 | 0.884 | 0.759 |
| 10000 | 1 | 1.009 | 0.976 | 0.937 | 0.904 | 0.880 | 0.761 |
| 20000 | 0.2 | 1.026 | 0.983 | 0.930 | 0.880 | 0.835 | 0.778 |
| 20000 | 1 | 1.027 | 0.983 | 0.930 | 0.879 | 0.834 | 0.779 |

- **Below 75° the formula follows the angle.** At sea level it is 0.87-1.27 of MulderTable at 0-65° on the whole grid, against 0.14-1.01 for CAPRICE94 with cos²θ; at 1150 m 0.83-1.07. In the Reyna form the inclined spectrum is the vertical one at E·cosθ times cos³θ, which flattens the angular dependence at high energies as the full calculation does, though not quite as much: at 20 000 g/cm² the ratio falls from 1.05 at 0° to 0.87 at 65°.
- **Along the vertical the formula is above the reference at sea level**, by 17-19 % under 1000 g/cm², 12-14 % under 2000 and 4-7 % from 5400 g/cm² on; it is a fit to measurements at sea level, as GCCLY15 is. At 1150 m, where MulderTable is higher, the two agree within 1-4 % along the vertical: the formula at sea level happens to match the full calculation at the altitude of a site, at these thresholds.
- **At 75° the other branch takes over**, and the ratio drops: 0.80-0.83 at 0 m, 0.66-0.78 at 1150 m. The two branches of the function do not meet at 75°: the integral of the branch from 75° over that of the branch below it, at the same angle, is 0.63-0.66 under 1000-2000 g/cm² and 0.99 under 20 000 g/cm². The jump is kept as the function has it.
- **Beyond 75° the ratio goes on falling**, faster under more rock (figure below; k = 1 GeV). At 80° it is 0.75, 0.64 and 0.49 of MulderTable at sea level under 1000, 5400 and 20 000 g/cm², at 84° 0.64, 0.48 and 0.29; at 1150 m 0.61, 0.57 and 0.46 at 80°, 0.49, 0.41 and 0.27 at 84°. The default table ends at 75.5°; for the figure the tables are built to 84.3°.
- **Kinetic energy or momentum.** Taking the momentum of the threshold instead of its kinetic energy would lower the integral along the vertical by 3.4 % under 1000 g/cm², 2.6 % under 2000, 1.4 % under 5400 and 0.4 % under 20 000 g/cm² (0.8 % and less at 80°).

![Classic calculations over MulderTable against the zenith angle, three opacities, two altitudes](../img/classic_by_angle.png)

## The band of the test

`test_classic_over_mulder_along_the_vertical_under_2000_g_cm2_lies_in_the_band` holds the ratio along the vertical under 2000 g/cm², for both spectra, both altitudes and both thresholds, to 0.85-1.10. The eight values are 0.870-1.069: CAPRICE94 0.963 and 0.966 at 0 m, 0.870 and 0.882 at 1150 m; CAPRICE97 1.069 and 1.060 at 0 m, 0.965 and 0.968 at 1150 m. Along the vertical cos²θ is 1 and the last bin cuts 0.4 % of the flux, so what is left is the spectrum and the altitude: the spectra lie within −16 % to +4 % of the reference per bin above 2 GeV/c (`docs/notes/reference.md`), and 1150 m raises the model by 11 % at this opacity. The band is the spread of the eight values widened by 0.02 below and 0.03 above; it fails on a change of the range table, of the threshold or of the integral that moves a value at its edge by more than 2-3 %.

## Not here

- Energy-loss straggling and the angular spread of the muons in the rock, and the geometry of a real site: the comparison is on slabs. A comparison on a real site stays outside the repository.
