# Changelog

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
