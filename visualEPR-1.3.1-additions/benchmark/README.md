# Benchmark for automated assignment of solution EPR spectra

464 simulated continuous-wave EPR spectra with known composition. The question is how many radicals a spectrum contains and which nuclei couple in each of them. The benchmark does not depend on visualEPR and can be used with any program.

## Files

| File | Content |
|---|---|
| `spectra.jsonl` | one spectrum per line: `id`, `frequency_GHz`, `field_start_G`, `field_end_G`, `points`, `intensity` (first derivative, 20000 units from lowest to highest point) |
| `truth.jsonl` | the answers: `composition` and all generating parameters |
| `score.js` | scores a table of results |
| `baselines/` | results of visualEPR 1.1.0 and 1.2.0 |
| `run.js` | fits the spectra with visualEPR |
| `make_all.js` | generates all spectra from their seeds and compares them with the stored ones |
| `make_series_IV_V.js`, `make_series_VI.js` | separate generators of Series IV-VI |

## Task

Use the field, intensity and frequency, the allowed elements H and N, and a limit of three radicals. For Series III use the true number of radicals as the limit. In Series III, visualEPR was also limited to two nuclear groups per radical and three equivalent nuclei per group, instead of its defaults of four and twelve. State any such limits together with your results. Do not use the other entries of `truth.jsonl`. Report a table with the columns `id` and `composition`:

```
id,composition
IV-001,1N
IV-040,1N+1H / 1N+2H
```

A slash separates radicals and a plus sign separates groups of equivalent nuclei. `2H` means one group of two equivalent protons, and `1H+1H` two different protons. The order does not matter.

`node benchmark/score.js my_results.csv` prints the number of spectra with the correct number of radicals and with the complete correct composition. Missing spectra count as wrong.

## Series

| Series | Spectra | Content | visualEPR 1.1.0 | visualEPR 1.2.0 |
|---|---|---|---|---|
| I | 140 | 1-3 radicals, S/N 200, 50, 20 | 118 | 130 |
| II | 140 | as I, second generator | 116 | 126 |
| III | 24 | 4-5 radicals, S/N 200, 50 | 12 | 19 |
| IV | 69 | as II, new seeds | 58 | 61 |
| V | 31 | phase error of 2-12 degrees | 13 | 28 |
| VIa | 20 | six unresolved protons per radical | 20 | 20 |
| VIb | 20 | second radical with 2-10% of the weight | 17 | 17 |
| VIc | 20 | field modulation of 0.5-1.2 linewidths, not declared | 15 | 16 |

Series I-III were in view while the search of visualEPR was improved. Tune a new method on these and report Series IV-VI separately. Series IV and V are a subset, fixed in advance, of the spectra that the generator makes.

Each radical has one nitrogen (7.5-17 G) and up to two groups of one or two protons (1-14 G, at least 1.2 linewidths). In Series III there is at most one group of protons. Linewidths are 0.4-1.0 G peak to peak, the Lorentzian fraction is 20-100% and g is 2.005-2.007. S/N is the peak-to-peak height divided by twice the standard deviation of the noise.

## Limits

The spectra are calculated, not measured, and use the same equations as visualEPR. Series V and VI contain the only departures. Every radical has exactly one nitrogen, so a method that assumes this has an advantage that it will not always have with real samples. Field drift, saturation, slow motion and other nuclei are not covered.

## License and citation

MIT, as the program. Please cite the visualEPR article and https://doi.org/10.5281/zenodo.25602582.
