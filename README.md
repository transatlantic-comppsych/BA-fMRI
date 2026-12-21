# BA-fMRI

Code for the paper on behavioural activation (BA) for adolescent depression and reward-related striatal activity
during the monetary incentive delay (MID) task (manuscript JADR-D-26-00436).

| Path | Contents |
|---|---|
| `CBT_mfq2.R` | MFQ mixed-effects models and plots of the original submission |
| `combineEventfiles.R` | combines the BIDS MID `events.tsv` files into `combinedEvents.csv` |
| `do_chauffeur.tcsh` | renders the Figure 2 slices (AFNI `@chauffeur_afni`) |
| `cbt-time-{anticipatory,consummatory}-mask-…+tlrc` | voxelwise group × time 3dLME results of the original submission |
| `revision_analyses/` | all analyses of the revised manuscript (reviewer responses), with their own README |

## Data

- Imaging: OpenNeuro ds004627, version 1.2.0 or later (https://doi.org/10.18112/openneuro.ds004627.v1.2.0). The dataset's `derivatives/` folder holds the
  first-level maps, confounds and group-analysis inputs used here.
- Clinical and behavioural data: https://github.com/transatlantic-comppsych/CATD-study, including the analysis tables
  in `BA-fMRI_supplement/`.

Only participants who agreed to public data sharing are included, so analyses rerun on the public data will not
reproduce the published estimates exactly. To rerun the analyses outside NIH, follow
`revision_analyses/README.md`, section "Reproducing the analyses with the public data".
