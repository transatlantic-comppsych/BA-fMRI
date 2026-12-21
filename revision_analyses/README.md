# Revision analyses (JADR-D-26-00436, reviewer responses)

Code written for the manuscript revision. **Code only**: inputs, intermediate tables and results are not tracked in git.
The analyses were run at NIH on the full data. Researchers elsewhere can rerun most of them on the publicly released
data; the next section explains how. The sections after it describe the code and the NIH run. HPC rules for running
this code on NIH Biowulf: `AGENTS_biowulf.md` (https://hpc.nih.gov/AGENTS.md).

## Reproducing the analyses with the public data

### What is public

| Source | Contents used here |
|---|---|
| OpenNeuro ds004627 (CAT-D imaging), version 1.2.0 or later (earlier versions have no `derivatives/`), https://doi.org/10.18112/openneuro.ds004627.v1.2.0 | `derivatives/`: per-run FitLins first-level maps, design matrices, model files and confounds for the analysed MID runs; 3dLME data tables; analysis masks; the published cluster map. Raw BIDS data (MID BOLD, `events.tsv`, `sessions.tsv`) for rerunning preprocessing or the task/medication summaries. See `derivatives/README.md` in the dataset. |
| CAT-D repository, https://github.com/transatlantic-comppsych/CATD-study, folder `BA-fMRI_supplement/` | per-scan, MFQ, MID-event and clinical tables for the analysed participants (see its `README.md`) |
| This repository | all analysis code |

**Sample.** Only participants who agreed to public data sharing are in the public data:

| | Analysed | CAT-D supplement | OpenNeuro derivatives |
|---|---|---|---|
| Participants (BA / non-BA) | 64 (18 / 46) | 45 (11 / 34) | 46 (11 / 35) |
| Scans | 153 | 105 | 106 |

The public run uses the 105 scans in the CAT-D supplement for every analysis, so that all models use the same
participants. Estimates and *p* values will therefore differ from the published ones. The voxelwise group × time model
in particular may give different clusters, or none. The ROI analyses of the clusters therefore use the published
cluster map (step 4 below).

### Software

R with lme4, lmerTest, emmeans, sjPlot, ggplot2, dplyr and performance; Python 3 with pandas, numpy, matplotlib,
Pillow and OpenCV; AFNI (3dLME also needs the R package nlme); bash. Versions used at NIH are in the Software section
below. Figure 2 needs Arial: it is found automatically on most systems, or set `ARIAL_DIR`.

### Steps

1. Download the public data: the CAT-D repository, and the `derivatives/` folder of ds004627. For example, with the
   OpenNeuro CLI or DataLad; the raw data are not needed for these steps.
2. Lay the public data out in the form the scripts read. This creates `<out>/rev`, `<out>/neda` and
   `<out>/clinical` and prints an `export` line that points the scripts at them:

   ```bash
   RA=<this repository>/revision_analyses
   python3 $RA/public_data/prepare_public_inputs.py <CATD-study> <ds004627>/derivatives <out>
   export REV_DIR=<out>/rev NEDA_DIR=<out>/neda CLINICAL_DIR=<out>/clinical MID_SHARE_DIR=<out>/not_public
   export REVISION_ANALYSES_DIR=$RA
   L=$REV_DIR/revised_sample_labelfix
   ```

3. Voxelwise models and Figure 2 (about 45 minutes on 4 cores at NIH; set `SLURM_CPUS_PER_TASK` and `SLURM_CPUS_ON_NODE` to use more):

   ```bash
   bash $RA/3dlme_rerun/run_3dlme.sh                     # analysis mask and data tables
   mkdir -p $REV_DIR/point5_baseline_adjusted
   python3 $RA/revised_sample_labelfix/build_followup_table.py $REV_DIR/3dlme_rerun/datatable_consummatory.txt \
       $REV_DIR/point5_baseline_adjusted/datatable_followup_consummatory.txt
   bash $RA/revised_sample_labelfix/run_labelfix_imaging.sh                    # group x time 3dLME, clusters, renders
   bash $RA/point5_baseline_adjusted/run_3dlme_baseline_adjusted.sh            # baseline-adjusted model
   bash $RA/revised_sample_labelfix/figures/manuscript_figures/range0016/render_0016.sh
   python3 $RA/revised_sample_labelfix/figures/manuscript_figures/compose_fig2.py
   ```

4. ROI and cluster analyses (Tables S4–S8), with `CLUSTER_MAP` set to the published clusters. The code
   labels cluster 1 as right NAc and cluster 2 as left putamen, so do not use the public-sample clusters here:

   ```bash
   bash $RA/extract_roi_psc.sh $REV_DIR                  # Brainnetome ROI masks
   export CLUSTER_MAP=<ds004627>/derivatives/ba_fmri/clust_map_consummatory_published.nii.gz
   python3 $RA/revised_sample_labelfix/nzmean/extract_nzmean.py
   Rscript $RA/revised_sample_labelfix/nzmean/roi_lme.R .
   Rscript $RA/revised_sample_labelfix/nzmean/roi_table_s4s5.R . s4s5_nzmean.csv
   Rscript $RA/revised_sample_labelfix/nzmean/imaging_effect_sizes.R
   Rscript $RA/revised_sample_labelfix/nzmean/point5_baseline_adjusted/roi_baseline_adjusted.R
   ```

5. MFQ models, reaction times, Figure 1, clinical outcomes (Tables S2, S9–S15):

   ```bash
   for f in mfq_sensitivity mfq_sensitivity_with_sessions mfq_effect_sizes mfq_reliable_change \
            mfq_extended_followup mfq_collab_model; do
     Rscript $RA/revised_sample_labelfix/point4_mfq_baselinerule/$f.R; done
   Rscript $RA/revised_sample_labelfix/rt/rt_lme.R
   Rscript $RA/revised_sample_labelfix/figures/manuscript_figures/figure1_manuscript.R $L/3dlme_rerun/datatable_anticipatory.txt labelfix
   (cd $L/figures/manuscript_figures && python3 $RA/revised_sample_labelfix/figures/manuscript_figures/compose_fig1.py labelfix)
   Rscript $RA/revised_sample_labelfix/figures/figure1_mfq.R $L/3dlme_rerun/datatable_anticipatory.txt labelfix_final
   Rscript $RA/clinical_outcomes/clinical_outcomes.R
   Rscript $RA/clinical_outcomes/process_descriptives.R
   Rscript $RA/clinical_outcomes/followup_intervals.R
   ```

Outputs are written under `$REV_DIR`, in the folder that mirrors each script's location here.

**Rerunning.** If a voxelwise model's output already exists, the scripts in step 3 stop. Set `EXISTING=refit` to
replace it (needed whenever the input data changed) or `EXISTING=reuse` to keep it. **Paths** of the output,
derivatives and repository folders must not contain spaces.

The original submission's MFQ model (`../CBT_mfq2.R`) can be run in
`<out>/neda/CBT-fmriprep-v21-afni-lme-confoundsfix-v3-just-random-intercept-with-gm-mask-corrected/`, where
`prepare_public_inputs.py` writes its input table (original timing, public sample).

### Other analyses with the public data

- **Medication, MID task and staircase summaries.** `medication_table.py`, `mid_task_summary.py`, `mid_staircase.py`
  and `point4_mfq/later_visits_inventory.py` take the downloaded ds004627 BIDS folder as `<bids_dir>`, and
  `$REV_DIR/3dlme_rerun/datatable_consummatory.txt` as `<datatable.txt>`. Not tested outside NIH.
- **Motion QC.** Per-scan FD and DVARS are in `ba_fmri_scans.csv`, and the full confounds are in
  `derivatives/fmriprep_confounds/`. (`scan_dvars.py` reads the NIH fMRIPrep folders.)
- **First-level models.** These can be refitted from the raw data: run fMRIPrep 21.0.0, then FitLins with each run's
  `desc-model.json`, using the confounds files in `derivatives/fmriprep_confounds/`. The physiological and censoring
  regressors are already in those files. See `derivatives/README.md`.

### Not reproducible from the public data

These steps need NIH-internal files with dates or identifiers, or E-Prime exports. Their results are documented in
the response letter and supplement:

- de-identification (`deidentify_dates.py`, `clinical_deid/`);
- the construction of the analysis tables from the raw databases (`point4_mfq/align_ba_weekly.py`,
  `revised_sample_labelfix/build_labelfix_inputs.py`; the public tables are their outputs);
- the sample-selection history and QC checks (`selection_history.py`, `unexplained_exclusions.py`,
  `grep_selection_code.sh`);
- E-Prime timing (`mid_eprime_timing.py`);
- the supplement text tables (`nzmean/build_supp_tables_nzmean.py`, which needs the supplement text);
- `compose_fig2.py --find-placement`, which needs the original Figure 2 panel images; the default run uses the
  saved placement.

## Paths

All locations are configurable. The roots are defined once per language in `config/paths.R`, `config/paths.py` and
`config/paths.sh`, and each can be overridden with an environment variable. The defaults are the NIH Biowulf locations
used for the revision (inputs and outputs in `/data/MBDU/ainielsond/claude_help_with_CBT_paper/`, which has the same
folder layout as this directory):

| Variable | Default (Biowulf) | Contents |
|---|---|---|
| `REV_DIR` | `/data/MBDU/ainielsond/claude_help_with_CBT_paper` | analysis inputs and outputs (same layout as this folder) |
| `MID_SHARE_DIR` | `/data/MBDU/mid_share` | BIDS data, fMRIPrep and FitLins derivatives |
| `NEDA_DIR` | `/data/MBDU/neda` | original paper inputs (analysis masks, data tables) |
| `CLINICAL_DIR` | `/data/MBDU/ainielsond/CBT_clinical_analsysis` | de-identified clinical/behavioural databases |
| `BA_FMRI_DIR` | the repository containing this folder | this repository |

Scripts can be run from any directory. R scripts and shell scripts change into the folder under `REV_DIR` that
mirrors their own location here (e.g. `revised_sample_labelfix/nzmean/roi_lme.R` works in
`$REV_DIR/revised_sample_labelfix/nzmean`), so relative input/output paths keep working. Python scripts import the
roots from `config/paths.py`; helpers that take file arguments are fully portable already (usage below).

For Slurm jobs (`.sbatch`, and `.sh` files with `#SBATCH` headers) Slurm runs a copy of the script, so set
`REVISION_ANALYSES_DIR` to this folder if the repository is not at the default Biowulf location, and pass overrides with
`sbatch --export=ALL,REV_DIR=...`. The `#SBATCH --output` lines contain fixed paths; edit them if needed.

## Software

Versions are those used for the revision on Biowulf (Lmod modules, December 2026): `module load R python afni`.

| Software | Version | Used for |
|---|---|---|
| R | 4.6.1 | all `.R` scripts; also called by AFNI 3dLME |
| lmerTest / lme4 | 3.2.1 / 2.0.6 | linear mixed-effects models (Satterthwaite tests) |
| emmeans | 2.0.4 | model-estimated means (extended follow-up and collaborator MFQ models) |
| sjPlot | 2.9.0 | model tables (Figure 1 / MFQ model tables) |
| ggplot2 | 4.0.3 | figures |
| dplyr | 1.2.1 | data handling (Figure 1 model tables, reaction-time model) |
| performance | 0.18.2 | model checks (Figure 1 script) |
| nlme | 3.1.169 | required by AFNI 3dLME |
| Python | 3.10.8 | all `.py` scripts |
| pandas / numpy | 2.0.3 / 1.24.4 | data handling |
| scipy | 1.11.1 | Fisher exact tests (medication table) |
| openpyxl | 3.1.2 | reading `.xlsx` (de-identification, E-Prime exports, sample-selection checks) |
| matplotlib / Pillow | 3.7.2 / 9.2.0 | composing Figures 1 and 2 |
| OpenCV (`cv2`) | 4.6.0 | composing Figure 2 (`compose_fig2.py`; Arial from `/usr/local/share/fonts/msttcorefonts` on Biowulf, or `ARIAL_DIR`) |
| AFNI | 26.3.17 (`AFNI_26.3.17`, linux_rocky_8) | 3dLME, 3dClusterize, 3dROIstats, 3dcalc, 3dresample, @chauffeur_afni |
| bash, Slurm | Biowulf defaults | shell wrappers and batch jobs |

Upstream processing (not run by this code; produces its imaging inputs): fMRIPrep 21.0.0 and FitLins 0.9.2
(`/data/MBDU/mid_share/code/fitlins`, AFNI 3dREMLfit estimator).

## External input files

Everything below is outside this repository and must exist (paths relative to the configurable roots). Files marked
*dates* contain exact dates (PHI); scripts read them but write only day offsets or year-month. All other inputs are
created by the scripts themselves, in the order of the table in the next section, starting from an empty `REV_DIR`.

| Input | Contents | Used by |
|---|---|---|
| `$NEDA_DIR/CBT-for-paper/outpatient_data_with_scanner_with_confoundfix_with_eventfiles.csv` (*dates*) | scan-level table of the original analysis (MFQ/SCARED at scan, medication, visit labels) | `deidentify_dates.py` (run with `--anchor-col acq_date.x`), `point4_mfq/align_ba_weekly.py` |
| `$NEDA_DIR/CBT-for-paper/ba.csv` (*dates*) | BA participants' weekly session MFQ | `point4_mfq/align_ba_weekly.py` |
| `$NEDA_DIR/CBT-for-paper/combinedEvents.csv` | MID events of all runs (from BIDS `events.tsv`) | `rt/rt_lme.R`, `catd_supplement/` |
| `$NEDA_DIR/CBT-for-paper/caudate_putamen_nac_gp_resampled_MNI+tlrc`, `MNI152-gm-mask.nii.gz` | striatum + GP analysis mask and grey-matter mask | `3dlme_rerun/run_3dlme.sh`, `extract_roi_psc.sh` |
| `$NEDA_DIR/CBT-fmriprep-v21-afni-lme-confoundsfix-v3-just-random-intercept-with-gm-mask-corrected/forafnirunMFQ_{anticipatory,consummatory}_compareCBTtoNot-corrected.txt` | original 3dLME data tables (153 scans; point to the FitLins maps) | `3dlme_rerun/run_3dlme.sh` (everything downstream) |
| Earlier data-table versions under `$NEDA_DIR/CBT-fmriprep-v21-afni-lme-confoundsfix*/` (see the scripts) | sample-selection history | `selection_history.py`, `unexplained_exclusions.py` only |
| `$MID_SHARE_DIR/data/derivatives/fitlins/basic_model_eshift_fmriprep_v21_0_0_confoundsfix/sub-*/ses-*/run-*/…_contrast-{anticipatory,consummatory}_stat-effect_statmap.nii.gz` | FitLins first-level effect maps | all voxelwise models, ROI/cluster extraction |
| `$MID_SHARE_DIR/data/derivatives/fmriprep/fmriprep_v21.0.0{_confounds_fix,}/sub-*/out/sub-*/ses-*/func/*_task-mid_run-*_desc-confounds_timeseries.tsv` | fMRIPrep confounds | `scan_dvars.py` |
| `$MID_SHARE_DIR/data/bids_defaced_eshift/sub-*/sub-*_sessions.tsv` (*dates*), `…/func/*_events.tsv` | per-session MFQ and medication; MID events | `point4_mfq/later_visits_inventory.py`, `medication_table.py`, `mid_task_summary.py`, `mid_staircase.py`, `unexplained_exclusions.py`, `catd_supplement/` |
| `$MID_SHARE_DIR/notebooks/merged_qc_fmriprep_v21.0.0.csv` | scan QC ratings | `unexplained_exclusions.py` |
| `/data/MBDU/MID1/Behav_data/ORIG/*.xlsx` (passed as an argument) | E-Prime exports of the MID task | `mid_eprime_timing.py` |
| `$CLINICAL_DIR/MASTER_DATABASE_CLINICAL_deidentified.csv` | de-identified clinical database (day offsets, year-month) | `clinical_outcomes/*.R`, `catd_supplement/` |
| `$CLINICAL_DIR/MASTER_DATABASE_{CLINICAL,BEHAVIOURAL}*.xlsx` (*dates*, identifiers) | original databases | `clinical_deid/deidentify.py` only (not needed once the de-identified CSVs exist) |
| Supplement text export (Google Doc as plain text) | current Tables S4–S8 text, for cell-by-cell replacement | `nzmean/build_supp_tables_nzmean.py` |
| `$NEDA_DIR/CBT-for-paper/consummatory_images_chauffeur/img_16-17.{axi,sag,cor}.png` | the original paper's Figure 2 panels | `compose_fig2.py --find-placement` only (recomputes `placement.json`) |
| AFNI atlases/templates: `Brainnetome_1.0`, `MNI152_2009_template.nii.gz` | ROI definitions; underlay for figures | `extract_roi_psc.sh`; figure renders |
| `$BA_FMRI_DIR/cbt-time-consummatory-mask-…+tlrc` (in this repository) | original paper's voxelwise output | original-model render in `run_labelfix_imaging.sh` (the "before" image for `compose_fig2.py`) |

The original Figure 2 is a hand-made composite (slice panels, labels, colour bar), so `compose_fig2.py` edits that image
rather than rebuilding its layout: where the label-fix render differs from the original-model render (both at colour range
±0.008), the label-fix pixel replaces the manuscript pixel; then where the ±0.016 render differs from the ±0.008 render, the
±0.016 pixel replaces it, and the colour-bar labels are redrawn. Run from the clean test inputs, it reproduces the
manuscript's `Figure2_labelfix_range0016.png` byte for byte, and `--find-placement` recomputes the same panel placement.
Its inputs from the original figure (the image and the panel placement) are in this repository, in
`revised_sample_labelfix/figures/manuscript_figures/compose_inputs/`.

Tested end to end on 2026-12-19 from an empty `REV_DIR` in a clean shell (`env -i`, modules only): all steps run, and
every table, rendered panel, Figures 1 and 2 and voxelwise map matches the manuscript outputs (tables byte-identical or within 1e-10 relative;
3dLME maps identical, baseline-adjusted map within 5e-6).

The public-data route (first section) was tested on 2026-12-21 the same way, from the CAT-D supplement and the
OpenNeuro derivatives only, with every NIH root pointed at an empty folder and no `module` command: all steps listed
there run. It was tested on Linux only.

## Final analysis sample ("label-fix" sample): 64 participants, 153 scans (BA 18 / non-BA 46)

| Step | Script(s) | Produces / used for |
|---|---|---|
| De-identified scan/visit tables (day offsets) | `deidentify_dates.py <input.csv> <output.csv> [--id-col SDAN] [--anchor-col COL] [--no-offsets]`; the manuscript copy used `--anchor-col acq_date.x` (offsets are informational; no analysis reads them) | `outpatient_deidentified.csv` |
| BA weekly MFQ aligned to scan days; later MFQ visits | `point4_mfq/align_ba_weekly.py <ba.csv> <outpatient.csv> point4_mfq/ba_session_mfq_aligned.csv <datatable_consummatory.txt>`; `point4_mfq/later_visits_inventory.py <datatable.txt> <bids_dir> <out.csv>` | MFQ inputs for sensitivity models |
| Label-fix inputs (one BA participant's times shifted +35 d) | `revised_sample_labelfix/build_labelfix_inputs.py` | data tables, MFQ inputs |
| Voxelwise group × time 3dLME, clusters, Figure 2 base render | `revised_sample_labelfix/run_labelfix_imaging.sh` (models as `3dlme_rerun/run_3dlme.sh`) | cluster masks, Figure 2 |
| Figure 2 panels at colour range ±0.016 | `revised_sample_labelfix/figures/manuscript_figures/range0016/render_0016.sh` | `range0016/fig2_labelfix_r0016_img_16-17.*.png` |
| Figure 2 (final composite) | `revised_sample_labelfix/figures/manuscript_figures/compose_fig2.py` (after both renders) | `Figure2_labelfix_range0016.png` |
| Figure 1 (MFQ trajectories) | `revised_sample_labelfix/figures/manuscript_figures/figure1_manuscript.R`, then `compose_fig1.py <label>`; model tables: `figures/figure1_mfq.R` | Figure 1 |
| MFQ sensitivity, effect sizes, reliable change, extended follow-up (baseline rule) | `revised_sample_labelfix/point4_mfq_baselinerule/*.R` (`baseline_rule.R` is a sourced helper) | Table S2; responses to R2 and R4 |
| Baseline-adjusted voxelwise model | `point5_baseline_adjusted/run_3dlme_baseline_adjusted.sh` (data table from `revised_sample_labelfix/build_followup_table.py <datatable_consummatory.txt> <out.txt>`) | Results (no surviving clusters) |
| Anatomical ROI masks (Brainnetome) | `extract_roi_psc.sh <outdir>` | `roi_masks/` |
| ROI and cluster mean PSC over covered (non-zero) voxels | `revised_sample_labelfix/nzmean/extract_nzmean.py` | ROI/cluster tables |
| ROI LMEs, effect sizes, baseline-adjusted ROI/cluster models, Tables S4–S8 | `nzmean/roi_lme.R .`, `nzmean/roi_table_s4s5.R . s4s5_nzmean.csv`, `nzmean/imaging_effect_sizes.R`, `nzmean/point5_baseline_adjusted/roi_baseline_adjusted.R`, `nzmean/build_supp_tables_nzmean.py labelfix <supplement text dump>` | Tables S4–S8 |
| Reaction-time model | `revised_sample_labelfix/rt/rt_lme.R` | Table S9 |
| Clinical database de-identification | `clinical_deid/deidentify.py` (Slurm: `deidentify.sbatch`; leak check: `check.py`) | de-identified clinical/behavioural CSVs |
| Clinician-rated, functional and process outcomes | `clinical_outcomes/clinical_outcomes.R`, `process_descriptives.R` | Tables S10–S15 |
| Interval from end of BA therapy to the 12-month KSADS and CGAS (per participant, days) | `clinical_outcomes/followup_intervals.R` | `clinical_outcomes/followup_intervals/ba_end_to_12month_intervals.csv` |
| Supporting checks cited in the response letter / supplement | `medication_table.py <datatable.txt> <bids_dir> <out.csv>`; `mid_task_summary.py <datatable.txt> <bids_dir> <out_prefix>`; `mid_staircase.py <datatable.txt> <bids_dir>`; `mid_eprime_timing.py <eprime_dir> <datatable.txt> <out.txt>`; `scan_dvars.py`; `selection_history.py`; `unexplained_exclusions.py`; `grep_selection_code.sh` | Table 1 medications, MID task description, QC (DVARS), sample selection |
| Public supplemental tables for the CAT-D data repository (participants with public CAT-D data only; no dates) | `catd_supplement/build_catd_supplement.py <CATD-study dir> <ds004627 dir> [<out dir>]` (needs the outputs of the steps above) | `CATD-study/BA-fMRI_supplement/` |
| Public data laid out for these scripts (outside NIH) | `public_data/prepare_public_inputs.py <CATD-study dir> <ds004627 derivatives dir> <out dir>` | see the first section |
