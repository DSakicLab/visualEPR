# A mixture at the limit of the method

**Sample:** PBN, late stage of an oxidation, average over about 14 h

## In the browser

1. Open https://dsakiclab.github.io/visualEPR/ and enter **9.859566 GHz** in Load. Then open `spectrum.csv`.
2. In Auto-fit, select H, N, C, solution, modulation 0.6 G, radicals at most 3, up to 4 groups per radical and 12 equivalent nuclei, and ignore a misfit below 0.5%.
3. Press **Find simplest model**.

## Expected result

| Weight (%) | Couplings (G) | Width (G) |
|---|---|---|
| 16.8 | N 15.626 | 0.663 |
| 39.4 | N 14.644, H 5.987 | 1.173 |
| 43.7 | H 2.590, N 14.539 | 0.927 |

R2 = 0.9862

## What it shows

Three radicals are found. Two have almost the same nitrogen coupling (14.644 and 14.539 G) and differ in the proton coupling (5.986 and 2.590 G). The misfit is far above the noise, and the program says so. **Try next:** set the limit to four and five. The program uses every radical it is offered, and the added ones change with the limit. They are not determined by the data.
