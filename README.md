# Code for: *Molecular Uncoupling of Adiposity and Metabolic Dysfunction: A Circulating Injury Signature Identifies a Hidden High-Risk Group*

This software file contains the R code for the **proteome- and metabolome-wide
association analyses** that underlie the main work — i.e. the analyses that relate
each circulating protein and metabolite to the adiposity-associated score (AAS) and
the metabolic-abnormality score (MAS), and from which the direction-stable
discordant molecular signature (Resilience / Injury programmes) is defined.

## Contents
| File | Analysis |
|------|----------|
| `01.wide-association-main-protein.R` | Proteome-wide association (PWAS) of 2,920 plasma proteins (UKB-PPP) against the adiposity (AAS) and metabolic (MAS) axes. Each molecule–axis association is fitted under both reciprocal orientations (molecule as outcome **and** as predictor; Models A and B), with each axis mutually adjusted for the other, in all participants and within metabolic-health / adiposity strata, and repeated in a low-inflammation (CRP ≤ 3 mg/L) subset. |
| `01.wide-association-main-meta.R` | Metabolome-wide association (MWAS) of the NMR metabolite panel against the AAS and MAS axes, with the same model framework. |

## Software environment
- **R** (version ≥ 4.3; analyses run under R 4.4.1).
- Packages: `dplyr`, `parallel` (covariate imputation used `mice`, performed
  during data preparation, which is not included here).
- Parallelisation uses `parallel::makeCluster`; adjust the requested core count
  (`detectCores() - n`) to the local machine.

## How to run
Each script contains the **association-modelling code only**. Data loading,
random-forest imputation and merging are not included, because the individual-
level UK Biobank data cannot be shared (see *Data availability*). To execute,
first assemble the input data frame `df` exactly as documented in the comment
header at the top of each script (and in *Inputs* below), then run the script.
Each writes per-molecule association statistics (effect estimate, standard
error, *t*/*z*, *P* value, analytic group, subset and sample size) to CSV files
(`Results_wide_association_prot/…` and `Results_wide_association_meta/…`), which
serve as input to the downstream signature-definition and scoring steps.

## Inputs (NOT included; UK Biobank-derived)
The scripts read individual-level UK Biobank data, which cannot be redistributed
(see *Data availability*). Required inputs are:
- baseline covariates (age, sex, region, ethnicity, education, physical activity,
  smoking, alcohol, sleep, diet, deprivation, total physical activity);
- the plasma proteomic matrix (UKB-PPP; Olink, 2,920 proteins);
- the NMR metabolomic matrix (Nightingale);
- adiposity/metabolic phenotypes and metabolic-health status
  (AAS, MAS and component traits; `Metabolic_Status` strata; CRP indicator).

Covariate missingness is imputed by random-forest multiple imputation (`mice`);
proteins and metabolites are z-standardised prior to modelling.

## Outputs
CSV tables of association statistics for every molecule × axis × analytic
group × subset, used to derive the direction-stable concordant/discordant
classification and the Resilience and Injury scores in subsequent steps.

## Data availability
Individual-level UK Biobank data cannot be shared under the UK Biobank Material
Transfer Agreement. They are available to approved researchers through
application to the UK Biobank (https://www.ukbiobank.ac.uk). The code can be
inspected and adapted, but full re-execution requires independent UK Biobank
data access. No individual-level data are included in this software file.

## Notes for reviewers
- The scripts contain the association-modelling code only; data loading,
  imputation and merging are omitted because the underlying UK Biobank data
  cannot be shared. The required structure of the input data frame `df` is
  documented in the comment header of each script.
- The scripts implement the bidirectional, mutually adjusted association
  framework described in the Methods: each molecule–axis association is fitted
  with the molecule as outcome and as predictor (Models A and B), each axis
  mutually adjusted for the other, in all participants and within metabolic-
  health / adiposity strata, and repeated in a low-inflammation (CRP ≤ 3 mg/L)
  subset.
