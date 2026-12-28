# Two overlapping PBN signals

**Sample:** PBN with an iodine system in toluene, 370 nm

## In the browser

1. Open https://dsakiclab.github.io/visualEPR/ and enter **9.86783 GHz** in Load. Then open `spectrum.csv`.
2. In Auto-fit, select H, N, C, solution, modulation 0.6 G, radicals at most 2, up to 4 groups per radical and 12 equivalent nuclei, and ignore a misfit below 0.5%.
3. Press **Find simplest model**.

## Expected result

| Weight (%) | Couplings (G) | Width (G) |
|---|---|---|
| 56.4 | N 8.079 | 0.581 |
| 43.6 | H 1.789, N 13.497 | 0.727 |

R2 = 0.9898

## What it shows

The search is limited to two radicals. A triplet (8.079 G) and a triplet of doublets (13.497 and 1.789 G) describe the spectrum. They are tentatively assigned to oxo-PBN and its adduct with PBN. **Try next:** set the limit to three. The program then keeps the two radicals and adds a small phase error (about -2.7 degrees), not a third radical.
