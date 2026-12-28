# Case studies

Each folder holds a spectrum, the settings, the expected result and a short explanation. Supporting Information 4 of the article discusses the examples in detail.

| Folder | Topic | R2 |
|---|---|---|
| [A](A/README.md) | Two overlapping PBN signals | 0.9898 |
| [B](B/README.md) | Chlorine isotopes | 0.9972 |
| [C](C/README.md) | A mixture at the limit of the method | 0.9862 |
| [D](D/README.md) | Small protons and carbon satellites | 0.9997 |
| [DMPO_UV-hydrochar-iodide](DMPO_UV-hydrochar-iodide/README.md) | Published mixture of DMPO adducts | 0.9816 |
| [DMPO_UV-bisulfite](DMPO_UV-bisulfite/README.md) | Published mixture of DMPO adducts | 0.9420 |

`node case_studies/run.js B` repeats a fit on the command line and compares it with the expected result. Without a name, all examples are fitted, which takes several minutes.

For a time series, open [visualEPR-kinetics with its example](https://dsakiclab.github.io/visualEPR/visualEPR-kinetics.html?example).

## Sources

A-D were recorded in our laboratory. The reaction behind A-C is described in G. Zubčić et al., J. Phys. Chem. A 2024, 128, 2574-2583, https://doi.org/10.1021/acs.jpca.3c07892. The field was not calibrated, so do not use these data for absolute g values.

The two DMPO traces were digitized by I. Spackman, https://github.com/spackman/simulated_data_epr_evidence_for_PFAS_degradation_review (MIT license), interpolated to 1024 points and rescaled. Their frequencies are estimates. Rights in the original figures remain with their holders, and the license of this repository does not cover them.
