# Small protons and carbon satellites

**Sample:** CTPO, 0.1 mM in toluene

## In the browser

1. Open https://dsakiclab.github.io/visualEPR/ and enter **9.859203 GHz** in Load. Then open `spectrum.csv`.
2. In Auto-fit, select H, N, C, solution, modulation 0.04 G, radicals at most 3, up to 4 groups per radical and 12 equivalent nuclei, and ignore a misfit below 0.5%.
3. Press **Find simplest model**.

## Expected result

| Weight (%) | Couplings (G) | Width (G) |
|---|---|---|
| 100.0 | N 14.272, H 0.431, 12 x H 0.240, 5 x 13C 5.970 | 0.202 |

R2 = 0.9997

## What it shows

One radical explains the whole spectrum: nitrogen (14.272 G), twelve methyl protons (0.240 G), one ring proton (0.431 G) and natural-abundance 13C (5.97 G). The weak satellites are not a second radical. The number of carbon sites is an effective value. This search takes several minutes.
