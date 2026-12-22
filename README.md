# NPS–epigenetic-aging-ReDLat

Code and processed data for the manuscript:

**"A frontotemporal lobar degeneration-specific multisystem epigenetic aging signature of neuropsychiatric symptoms in a Latin American cohort"**
Rivera-Caballero et al., *<journal>*, <year>.

We test whether a higher burden of neuropsychiatric symptoms (NPS; NPI-Q total ≥ 3 versus 0–2)
is associated with epigenetic age acceleration (EAA) across a 26-clock DNA-methylation panel in a
multi-country Latin American cohort (ReDLat). Associations are estimated in diagnosis-stratified
models — frontotemporal lobar degeneration (FTLD), Alzheimer's disease (AD) and cognitively
unimpaired controls (CN) — and in a pooled dementia sample (AD + FTLD), with diagnostic
specificity tested through an NPS-by-diagnosis interaction.

## Repository structure

- `Data/` — processed data needed to reproduce the analyses.
- `Code/` — analysis scripts (Python).
- `figures/` — code to reproduce the figures (`.py` for Python, `.R` for R).
- `requirements.txt` — Python dependencies.
- `install_packages.R` — R dependencies (Figure 2).
- `LICENSE` — MIT.

## The 26-clock panel

The panel comprises 26 DNA-methylation measures, grouped for presentation into three families
(first/second-generation, next-generation, and organ- and system-specific clocks). For the 24
age-based clocks, EAA is the residual of DNA-methylation age on chronological age; IntrinsicCapacity
and DunedinPACE are reported on their native scales. Intrinsic EAA (IEAA) is computed by additionally
adjusting each measure for blood-cell composition.

## Analyses (`Code/`)

- **Primary regression** — diagnosis-stratified ordinary least squares (FTLD, AD, CN) and a pooled
  dementia model (AD + FTLD). Outcome: z-scored EAA. Covariates: age, sex, smoking, years of
  education, NPS-related medication count and dementia severity (CDR Sum of Boxes). Predictor: binary
  NPS burden (NPI-Q ≥ 3 versus 0–2). Reported as standardized β, Cohen's d and partial R², with
  Benjamini–Hochberg FDR correction across the 26 clocks.
- **Assumption checks** (per model) — Breusch–Pagan homoscedasticity; for heteroscedastic clocks,
  inference uses a restricted wild bootstrap (Rademacher weights, HC3 t-statistics, 10,000 resamples);
  linearity of continuous covariates via quadratic terms; generalized variance inflation factors.
- **NPS-by-diagnosis interaction** — diagnostic specificity, with CN as the reference group.
- **Sensitivity analyses** — global cognition (MMSE), functional ability (T-ADLQ), blood-cell
  composition (IEAA), sex-stratified models, adjustment for recruiting site and country (fixed
  effects), leave-one-country-out, Colombia-exclusion versus random equal-sized subsampling,
  characterization of the lower-NPS reference group, influential observations (Cook's distance and
  leave-one-out), functional form of the NPI-Q–EAA relationship (binary versus continuous and
  severity bands), and the behavioural-variant FTD subsample.

## Figures

- Most figures (Figure 1, Figure 3 and the Extended Data figures) are generated in Python with
  Matplotlib and assembled in Inkscape.
- The Figure 2 chord diagram is produced in R with `circlize`, and assembled in Inkscape.

## Software and dependencies

Python (≥ 3.11):

```
pip install -r requirements.txt
```

`pandas`, `numpy`, `statsmodels`, `scipy`, `matplotlib`, `openpyxl`.

R / RStudio (Figure 2):

```
Rscript install_packages.R
```

`readxl`, `circlize`, `dplyr`, `ggplot2`, `stringr`, `svglite` (`grid` ships with base R).

## How to run

Each script reads the dataset from `Data/` (the input path is set at the top of the script) and writes
result tables (Excel) or figures. Install the dependencies above, set the path if needed, and run the
script.

## Data availability

The processed data generated in this study, including the precomputed estimates for the 26
DNA-methylation clocks and the de-identified clinical and neuropsychiatric (NPI-Q) variables needed to
reproduce the analyses, tables and figures, are available in the `Data` folder of this repository. Raw
DNA-methylation data (Illumina EPIC IDAT files) and identifiable individual-level data are not shared,
owing to participant-privacy protections and ReDLat consortium data-governance policies. For questions
related to data requests, contact Hernando Santamaría-García (hernando.santamaria@javeriana.edu.co).

## Citation

> <full citation when published>

## License

MIT (see `LICENSE`).
