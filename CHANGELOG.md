# Changelog

## 1.2.0

- Search: several independent starts, new steps that split a radical or move a group of nuclei between radicals, and larger models that start from the best smaller ones
- With a limit of five radicals, the search is also repeated with a limit of four
- Phase error of the detection as an optional fitted parameter, one value per spectrum, used only when the data support it
- Misfit compared with the noise of the data, with a warning when structure is left in the residual
- Note on radicals with no nitrogen or several nitrogens
- Text files with two columns (field, intensity) can be loaded
- PNG export: line widths now scale with the picture
- Tests and benchmark generators added to the repository

## 1.1.0 (December 2026)

- Automatic model search with up to five radicals, anisotropy panel, import of ORCA and Gaussian results
