# Changelog

## 1.3.1 (December 2026)

- The logo and the link to visualEPR in visualEPR-kinetics and in the window for ORCA and Gaussian results bring visualEPR to the front. Before, nothing happened in some browsers. If visualEPR was closed, it is opened again
- Credits updated
- New in the repository: user manual, six case studies with expected results, and a benchmark of 464 simulated spectra with known composition, a scoring script, a generator and baseline results

## 1.3.0 (December 2026)

- visualEPR-kinetics: a new page for time series. It shows a series as a map and a surface, fits one set of radicals to all spectra and gives the amount of each radical over time
- A loaded file with three or more spectra is recognized as a series and can be opened in visualEPR-kinetics
- One or several spectra of a series can be sent to visualEPR, refined there and returned
- Export of a series as CSV, text, web page, Jupyter notebook and .eln archive, with the parameters of each radical
- Example series with 300 spectra from the study in J. Phys. Chem. A 2024, 128, 2574 (doi:10.1021/acs.jpca.3c07892)
- Logo and credits in visualEPR-kinetics and in the window for ORCA and Gaussian results

## 1.2.2 (December 2026)

- Electronic notebook: entries that were imported into eLabFTW and exported again can be opened in visualEPR
- Author and license are written in the text of the entry, because eLabFTW assigns an imported entry to the user who imports it. The license is also restored when an entry is opened
- A new fit is selected as the content of the notebook entry. Before, the entry could be saved with an earlier selected trace and without the fit
- An entry saved while a new search is running contains the last finished fit with its own spectrum. Before, the fit could be combined with the spectrum of the new search

## 1.2.1 (December 2026)

- Corrected field axis of Bruker files. In .DSC files, the width runs from the first to the last point, so the field step was too small by one part in the number of points (0.1% for 1024 points). Couplings and linewidths from earlier versions are too small by the same share. In .PAR files, the recorded range (GST, GSI) is now used before the set values (HCF, HSW), and the same correction applies
- Digitizer: reads a spectrum from a picture of a plot, in a separate window
- Electronic notebook: saves the spectrum, the fit and a figure as an .eln archive, a web page or a Jupyter notebook. An .eln archive can be opened again
- CSV files with two columns (field, intensity) can be loaded
- Tests for the digitizer and the notebook files

## 1.2.0

- Search: several independent starts, new steps that split a radical or move a group of nuclei between radicals, and larger models that start from the best smaller ones
- With a limit of five radicals, the search is also repeated with a limit of four
- Phase error of the detection as an optional fitted parameter, one value per spectrum, used only when the data support it
- Misfit compared with the noise of the data, with a warning when structure is left in the residual
- Note on radicals with no nitrogen or several nitrogens
- Text files with two columns (field, intensity) can be loaded
- PNG export: line widths now scale with the picture
- Tests and benchmark generators added to the repository
- Import of ORCA and Gaussian results

## 1.1.0 (December 2026)

- Automatic model search with up to five radicals, anisotropy panel

## 1.0.0

- Viewer and reader for EPR spectra with processing, manual simulation and export
