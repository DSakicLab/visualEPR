# Chlorine isotopes

**Sample:** PBN with N-chloro-N-hexyl-4-methylbenzenesulfonamide in toluene, 370 nm

## In the browser

1. Open https://dsakiclab.github.io/visualEPR/ and enter **9.854571 GHz** in Load. Then open `spectrum.csv`.
2. In Auto-fit, select H, N, Cl, solution, modulation 0.1 G, radicals at most 3, up to 4 groups per radical and 12 equivalent nuclei, and ignore a misfit below 0.5%.
3. Press **Find simplest model**.

## Expected result

| Weight (%) | Couplings (G) | Width (G) |
|---|---|---|
| 91.3 | H 0.742, 35Cl 6.208, N 12.305 | 0.390 |
| 8.7 | N 7.962 | 0.345 |

R2 = 0.9972

## What it shows

The lines look like three radicals, but 35Cl and 37Cl belong to the same adduct. The search finds one Cl-PBN radical (91.3%) and a nitrogen triplet (8.7%). **Try next:** remove Cl from the elements and look at what the program needs to replace it.
