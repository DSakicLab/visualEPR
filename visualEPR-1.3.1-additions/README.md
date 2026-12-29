![visualEPR](https://github.com/DSakicLab/visualEPR/blob/main/VisualEPRlogo.png?raw=true)

# visualEPR

Open, compare, simulate and fit continuous-wave EPR spectra in a web browser: **https://dsakiclab.github.io/visualEPR/**

Nothing is installed, and the spectra stay on your computer.

- **Load:** Bruker BES3T (.DSC/.DTA/.YGF) and ESP/WinEPR (.PAR/.SPC), JEOL, Magnettech (.XML), Adani/Linev (.JSON), JCAMP-DX, CSV and text files with two or three columns
- **Digitize:** reads a spectrum from a picture of a plot, such as a figure in an article
- **Process:** baseline correction, normalization, smoothing, derivatives, integrals, overlay and offset
- **Simulate:** mixtures of radicals in solution and in powders, including anisotropic *g* and hyperfine tensors, natural isotopes and field modulation. Calculated parameters can be imported from ORCA and Gaussian output files
- **Auto-fit:** searches for the simplest set of radicals and nuclei that explains the spectrum, and lists the alternatives
- **Kinetics:** [visualEPR-kinetics](https://dsakiclab.github.io/visualEPR/visualEPR-kinetics.html) fits one set of radicals to a whole time series and shows their amounts over time
- **Export:** SVG, PNG, CSV, JSON, and electronic notebook entries (.eln archive, web page, Jupyter notebook)

An automatic fit is a proposal. Check every radical against independent chemical evidence.

## Run it offline

Download the folder `docs` and open `index.html` in a browser.

## Use the fitting engine in Node.js

```js
const E = require('./docs/eprfit.js');
// field in G, intensity, frequency in Hz
const r = E.autoFit(field, intensity, 9.86e9, { regime: 'solution', elements: ['H', 'N'], modG: 0.1, maxRadicals: 3 });
console.log(r.label, r.r2, r.phase, r.excess, r.radicals);
```

`r.excess` is the misfit divided by the random noise of the data. A value well above 1 means that the model does not explain everything.

## Test

`node tests/test_engine.js` (Node.js 18 or later) and `node tests/test_tools.js` and `node tests/test_series.js` (Node.js 20 or later), no packages

The data of the article are at https://doi.org/10.5281/zenodo.25602582.

## Manual, case studies and benchmark

- **Manual:** the [tutorial](https://dsakiclab.github.io/visualEPR/visualEPR_tutorial.html) and `manual/visualEPR_user_manual.pdf`
- **Case studies:** `case_studies` holds six spectra with settings, expected results and explanations
- **Benchmark:** `benchmark` holds 464 simulated spectra with known composition. `node benchmark/score.js my_results.csv` scores the results of any program, and `node benchmark/make_all.js` generates the spectra again

## Example time series

`docs/02-KLOR_time-series.DSC`, `.DTA` and `.YGF`: 300 spectra of *N*-chloro-*N*-hexyl-4-methylbenzenesulfonamide with the spin trap PBN in toluene under illumination. If you use them, cite G. Zubčić, J. You, F. L. Zott, S. S. Ashirbaev, M. Kolympadi Marković, E. Bešić, V. Vrček, H. Zipse, D. Šakić, *J. Phys. Chem. A* **2024**, *128*, 2574–2583, https://doi.org/10.1021/acs.jpca.3c07892.

## License

MIT, see `LICENSE`.
