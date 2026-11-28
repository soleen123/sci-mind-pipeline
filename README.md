# Cortical morphometric similarity (MIND) after spinal cord injury

Analysis code for *Cortical Structure Shows Widespread Elevation in Morphometric
Similarity Early After Spinal Cord Injury* 

Authors:  Soleen R Nouri, Mackenzie Su, Oscar Ortiz1, Ryan W.J Loke, Kenneth Wong, Gergely David, Michèle Hubli, Patrick Freund, John L.K Kramer, Paulina S Scheuren

The pipeline:

1. builds a Morphometric INverse Divergence (MIND) network (Sebenius et al., 2023)
   for every structural MRI scan and computes each parcel's weighted nodal degree;
2. fits a linear mixed model of weighted nodal degree in each of the 400 Schaefer
   parcels, for the baseline group difference and the Group × Time interaction;
3. tests whether the two resulting effect-size maps are concentrated in any of the
   seven Yeo networks, against spin-test spatial nulls.

No participant data are included in this repository.

## Pipeline

| Step | Script | Language | Main output | Used by |
|---|---|---|---|---|
| 0b | `scripts/00b_map_schaefer_atlas.sh` | Bash (FreeSurfer) | `label/?h.Schaefer400_7Networks.annot` in every scan folder (Schaefer atlas mapped from fsaverage with `mri_surf2surf`) | 1 |
| 0 | `scripts/00_extract_tiv.R` | R | `TIV_per_subject.csv` (FreeSurfer eTIV averaged over each participant's longitudinal scans) | 1 |
| 1 | `scripts/01_compute_mind_wnd.R` | R | `wholecortex_nodal_degree.csv` (weighted nodal degree per scan and parcel) | 2, 3 |
| 2 | `scripts/02_derive_euler_numbers.R` | R | `euler_numbers.csv` (topological defects per participant, from the base template) | 3 |
| 3 | `scripts/03_mind_lmm_stats.R` | R | `MIND_PRIMARY_EULER_KR_stats_baseline_age.csv` (parcel-wise model results) and `MIND_within_group_time_trends_PRIMARY_EULER_KR.csv` (within-group slopes) | 5 |
| 5 | `scripts/05_network_spin_test.py` | Python | `network_difference_spin.csv` (network test against spin-test nulls) | – |

Shared R code is in `R/`: `constants.R` (every analysis constant, in one place),
`mind_functions.R` (the MIND estimator) and `prepare_model_data.R` (covariates for
the mixed models).

The figure scripts and the script that makes Table 1 are not included in this
repository (step numbers 4, 6 and 7).

## Methods in brief

**MIND (step 1).** Five vertex-wise FreeSurfer features (cortical thickness, sulcal
depth, grey-matter volume, surface area and mean curvature) are z-scored across all
cortical vertices of a scan, after removing medial-wall vertices and vertices with
zero thickness, volume or area. For each pair of parcels, the symmetric
Kullback–Leibler divergence between the two parcels' multivariate feature
distributions is estimated with a *k* = 1 nearest-neighbour estimator, and
converted to similarity as 1 / (1 + divergence). Weighted nodal degree is a parcel's
mean similarity to all other parcels. `R/mind_functions.R` is an R port of the
reference implementation (https://github.com/isebenius/MIND) and lists the three
deliberate differences (exact instead of approximate nearest-neighbour search;
medial-wall vertices removed before z-scoring; undefined divergences set to
missing).

**Mixed models (step 3).** For each parcel:
`wnd ~ time × group + age at baseline + sex + scanner + TIV + Euler number + (1 | participant)`,
fitted with REML (lme4). Time is months since injury (controls: aligned to the mean
SCI baseline). Fixed effects are tested with Kenward–Roger degrees of freedom
(emmeans, pbkrtest). The baseline group difference is evaluated at the mean SCI
baseline time (1.497 months); the Group × Time interaction is scaled to the mean
baseline-to-12-month interval (11.847 months). Both are converted to Hedges' *g*
with the pooled baseline standard deviation. P-values are corrected across the 400
parcels with the Benjamini–Hochberg false discovery rate.

**Network spin test (step 5).** For each effect map and each of the seven Yeo
networks, the statistic is the mean *g* of the network's parcels minus the mean *g*
of all other parcels. Each parcel is placed on the fsaverage sphere at the parcel
vertex nearest the mean of its vertices' sphere coordinates. 10,000 rotations are
generated with neuromaps (`gen_spinsamples`, `method="hungarian"`): each rotation is
applied to the left hemisphere and its mirror image to the right, and the Hungarian
algorithm assigns every parcel to exactly one rotated parcel. The two-sided p-value
is the proportion of rotations at least as far from the null mean as the observed
value (+1 correction), corrected across the seven networks of each map with
Benjamini–Hochberg FDR. Random seed: 20960805.

## Inputs you need

* FreeSurfer 7 longitudinal-stream output (`recon-all -base` / `-long`), one
  folder per scan named `<subject>_<session>.long.<subject>`, and one base
  template folder per participant.
* The Schaefer 400-parcel 7-network annotation mapped to each scan:
  `label/?h.Schaefer400_7Networks.annot` (step 0b makes these).
* `participants.csv`: subject, group (`control`/`SCI`), session-folder prefix
  (see `config/participants_example.csv`, which contains made-up codes).
* Timing table: subject, session (`BASE`, `FU02`, `FU06`, `FU12`), time since
  injury (`time_axis`), age, sex (0 male, 1 female), scanner, and optionally
  `exact_months` (months since the participant's own baseline scan).
  * SCI: `time_axis` = days from injury to scan / 30.
  * Controls (no injury): `time_axis` = the mean SCI baseline time since injury
    (`BASELINE_TIME_ANCHOR` in `R/constants.R`, 1.497 months) at their baseline
    scan, plus days since their baseline scan / 30 at each later scan. This
    puts both groups' baseline scans at the same point on the time axis.
* FreeSurfer `fsaverage` (sphere surfaces) and the Schaefer fsaverage annotations
  (`?h.Schaefer2018_400Parcels_7Networks_order.annot`) from the
  [CBIG repository](https://github.com/ThomasYeoLab/CBIG/tree/master/stable_projects/brain_parcellation/Schaefer2018_LocalGlobal).

## Setup

```bash
cp config/config_template.R config/config.R                 # then edit the paths
cp config/participants_example.csv config/participants.csv  # then edit
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

R packages are recorded with [`renv`](https://rstudio.github.io/renv/): open R in the
repository folder and run `renv::restore()`.

## Running

All commands are run from the repository root.

```bash
bash    scripts/00b_map_schaefer_atlas.sh --freesurfer-dir /path/to/freesurfer_longitudinal_output
Rscript scripts/00_extract_tiv.R
Rscript scripts/01_compute_mind_wnd.R
Rscript scripts/02_derive_euler_numbers.R
Rscript scripts/03_mind_lmm_stats.R
python  scripts/05_network_spin_test.py --fsaverage-dir $FREESURFER_HOME/subjects/fsaverage
        # add --annot-dir if the Schaefer .annot files are not in fsaverage/label
```

Step 0b needs FreeSurfer set up in the shell, and `fsaverage` (with the two
Schaefer fsaverage annotations in its `label` folder) inside the longitudinal
output folder, because `mri_surf2surf` looks for it there. It records the
checksum of the annotation files it used.

Results are written to `outputs/` (not shared). Each R script writes its R session
information there; step 5 writes `spin_metadata.json` (seed, package versions and
input checksums) and saves the rotations it used.

## Checks

`REPRODUCTION_LOG.md` lists the checks run on the study data, including a
comparison of the R MIND estimator with the reference Python implementation.

## Not in this repository

* Participant data and results.
* FreeSurfer longitudinal processing (`recon-all` cross-sectional, `-base`,
  `-long`), which was run with FreeSurfer's standard commands.
* The figure scripts and the Table 1 script.

## Software used for the published results

* FreeSurfer 7.4.1 (freesurfer-linux-ubuntu22_x86_64-7.4.1-20230614-7eb8460).
* R 4.5.0: FNN 1.1.4.1, freesurferformats 1.1.2, lme4 2.1-0, Matrix 1.7-3,
  emmeans 2.0.4, pbkrtest 0.5.5 (full list in `renv.lock`).
* Python 3.9.6: neuromaps 0.0.7, numpy 2.0.2, scipy 1.13.1, pandas 2.3.3,
  nibabel 5.3.3, scikit-learn 1.6.1 (`requirements.txt`).

## References

* Alexander-Bloch AF, et al. On testing for spatial correspondence between maps of human brain structure and function. *NeuroImage* 2018;178:540–551.
* Bates D, Mächler M, Bolker B, Walker S. Fitting linear mixed-effects models using lme4. *J Stat Softw* 2015;67(1):1–48.
* Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *J R Stat Soc B* 1995;57:289–300.
* Feingold A. Effect sizes for growth-modeling analysis for controlled clinical trials in the same metric as for classical analysis. *Psychol Methods* 2009;14:43–53.
* Halekoh U, Højsgaard S. A Kenward-Roger approximation and parametric bootstrap methods for tests in linear mixed models – the R package pbkrtest. *J Stat Softw* 2014;59(9):1–32.
* Kenward MG, Roger JH. Small sample inference for fixed effects from restricted maximum likelihood. *Biometrics* 1997;53:983–997.
* Kuhn HW. The Hungarian method for the assignment problem. *Naval Res Logist Q* 1955;2:83–97.
* Markello RD, Misic B. Comparing spatial null models for brain maps. *NeuroImage* 2021;236:118052.
* Markello RD, et al. neuromaps: structural and functional interpretation of brain maps. *Nat Methods* 2022;19:1472–1479.
* Schaefer A, et al. Local-global parcellation of the human cerebral cortex from intrinsic functional connectivity MRI. *Cereb Cortex* 2018;28:3095–3114.
* Sebenius I, et al. Robust estimation of cortical similarity networks from brain MRI. *Nat Neurosci* 2023;26:1461–1471.
* Yeo BTT, et al. The organization of the human cerebral cortex estimated by intrinsic functional connectivity. *J Neurophysiol* 2011;106:1125–1165.

## License

To be chosen before the repository is made public.
