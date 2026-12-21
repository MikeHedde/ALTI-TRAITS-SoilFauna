# ALTI-TRAITS — L3 Sampling Design, pilot V1

## Objective and reproducibility

Compare convergence of distributions of community body dimensions with number of sampling units (pitfall traps or earthworm monoliths) and number of measured individuals. Three representations use exactly the same measured individuals for the main comparison:

- S1: measured positive individual mass; carabid mass in mg as named in input; earthworm mass in input units.
- S2: arithmetic mean mass per observed species, estimated once for the pooled RMQS 2024–2025 carabid dataset and separately for earthworms, using all eligible individual masses, including incomplete sites. This removes observed intraspecific variation. Leave-one-site-out estimates are a separate sensitivity diagnostic.
- S3: species-level BETSI Body_length for carabids, Fresh_body_weight for earthworms (Bouché source). Native trait scales; length is not biomass. BETSI values = mean of distinct numeric values within each reference, then an unweighted mean of source means. For Bouché this is a central value of reported entries, potentially range bounds, not necessarily a measured arithmetic mean. No automatic fuzzy matching or imputation.

Length is the proposed body-dimension proxy for future Isopoda/Diplopoda. The current archive does not contain their individual-level datasets. Extension requires checking trait names, taxonomy, measurement units, sex/stage, and sampling-unit design.

Requires R >= 4.3, data.table, ggplot2 (tested with R 4.5.3, data.table 1.18.6.1 and ggplot2 4.0.5 in QuantEco-R). Run from this directory:

```bash
Rscript --vanilla R/run.R /path/to/ALTI-TRAITS-fauna ./outputs
```

First argument points to unzipped private data project with original directory structure. BETSI dump and processed earthworm RDS files are used. Original inputs are never modified. Input MD5 checksums and R session details are written on success. Use a fresh output directory for each run. Seed 20261221. The repository contains code and documentation only. Keep the input datasets and generated outputs outside Git until their publication has been approved; derived tables include unpublished empirical species means and coverage counts.

## Design, support and limitations

1. Carabidae: one pooled RMQS 2024–2025 dataset, Pitfall method only, nominal units 6 and 10 (PB1..PB6 / PB1..PB10). Site-year is the sampling entity; year and nominal effort are retained as protocol metadata. Repeated station labels across campaigns are kept separate; the overlap audit does not establish physical station identity. Trim whitespace from code suffixes; do not reinterpret alternative labels (BA, GB or impossible PB numbers) without deployment register. Station labels checked against ID prefixes. Require all nominal numbered units to appear in capture file; this does not prove complete deployment or valid trap effort and excludes sites with possibly empty traps. The 2025 sample includes many unweighed individuals. Pooled mass or abundance not equal to one excluded from S1. Captured abundance includes valid numeric counts even if unweighed.
2. Earthworms: quantitative records only, six replicates represented in raw records (all stages for unit completeness). Trait and separate count data: entire adults/subadults, no juvenile pooled weights or fragments. Existing validated mass RDS matched by station, replicate, individual ID; duplicate ID records rejected. Count-only and weighing-only records must not be added: counts are a distinct denominator and do not establish the fraction weighed. VERS2022 crosswalk used; subspecies records accepted only where observed binomial maps to one analysis taxon. Ambiguous complexes excluded, making common-support pool selective; not representative of the whole community. Unresolved taxa need a separately labeled sensitivity study after taxonomic approval.
3. Support: measured includes S1/S2 on identified, measured positive-mass records; common additionally requires BETSI value. Each row represents a measured individual; species means implicitly abundance-weighted through repeated individuals. Full observed trait coverage reported separately on captured abundance with available traits; main comparison is not reconstruction of unweighed individuals. Sites with zero eligible trait observations are counted in pool audit but not convergence curve.
4. Effort: the primary pooled curve uses a six-unit reference for every site-year. With exactly six nominal units, enumerate k-unit subsets up to 100, otherwise sample 100. In the ten-unit protocol, generate 100 uniform permutations of six of ten units, use the same reference for every k within a draw and the first k units as a nested subset; same draws for each scenario, scope and intermediate coverage where site support overlaps. This avoids changing the site-year population with k, or comparing six-unit errors against mixed six- and ten-unit denominators. Do not equate observed maximum effort with ecological truth. Use all ten units in a conditional sensitivity for the ten-unit campaign, with the same pooled empirical traits and scales. This is not a second primary dataset. Empty eligible subsets/references are invalid, not zeros. The count of eligible observations in the six-unit reference is summarized across draws; the min20 diagnostic uses its median.
5. Individual effort: select 5, 10, 15, 20, 25, 30 measured individuals without replacement, 100 replicates each. Fixed sites with at least 30 eligible individuals at full available extent (six or ten units); this is a measured-individual, not spatial-effort, comparison. Measurement-effort curve conditional on caught/eligible individuals, not a trap-based field sampling curve.
6. Distance: exact first Wasserstein distance on natural-log traits, divided by pooled cohort-and-scenario log-trait IQR for dimensionless convergence. Report site medians across draws, then median and 25th/75th percentiles across sites. Quantile and IQR errors likewise scaled; median_mean_log_error is mean-log error, not arithmetic CWM error. Equal weight per site-year (or site for earthworms). These are descriptive estimates, not independent-sample inference; check unique physical station IDs before inference for revisited sites. The 0.1 benchmark is illustrative (not validated); success fraction counts empty subsets as failures. Sensitivity with at least 20 eligible individuals at full extent helps diagnose optimistic distances at tiny sample sizes.
7. Fidelity vs S1: separately, pooled-median-and-IQR standardized log distributions and site median rank agreement at full available extent (six or ten units). These preserve relative trait positions but do not test equality of absolute masses. LOSO empirical diagnostic excludes focal-site individuals, reports support from elsewhere. Allometric diagnostic: species-level regression log(empirical mean mass) on log(BETSI value), at least five measured individuals per species; leave-one-species-out predictions. Calibration tests association, not equivalence. No allometric transformation is used in S3, as BETSI units and source/stage comparability are not fully verified in export. Cross-validation assesses prediction to held-out species, not prediction of within-species variability.
8. Repository: pilot under development on the feature branch. Do not copy raw inputs, original BETSI dump or generated analytical outputs into public GitHub without the project team's approval. Use the external input directory; the module's local outputs directory is ignored by Git.

## Outputs (CSV, PNG)

- coverage: complete/incomplete pooled groups, BETSI mass versus length coverage, mass support, common measured support. coverage_year_audit, site_year_protocol_audit and carabidae_site_year_overlap retain campaign QC; empirical_year_sensitivity checks shared species means before pooling.
- observed_species_coverage: species-by-cohort aggregated diagnostics; betsi_species_values: selected central values and reference counts.
- earthworm_taxonomy_resolution: unique vs ambiguous analysis-taxon mappings.
- carabidae_unit_audit, carabidae_site_code_audit, earthworm_mass_audit: QC.
- analysis_pool: complete and trait-supported sites.
- effort_curves, effort_curves_min20: pooled common-six curves, including restricted sample-size sensitivity. effort_curves_10trap_sensitivity (and its mass-scale sensitivity) reports the conditional ten-unit extension.
- individual_curves: convergence by number of measured individuals.
- distribution_fidelity, site_rank_agreement: relative distribution and site-rank comparison to S1.
- calibration_diagnostic, calibration_species_loo: allometric diagnostics with held-out species.
- mass_selection_proxy: carabid measured subset vs all captured trait-supported individuals (geometric means on native length).
- empirical_loso: focal-site data-reuse diagnostic for S2.
- figures: convergence by sampling unit and measured-individual count, common support.

## Before selecting a sampling protocol

Agree on target (relative body-dimension location, tails, spread, full distribution), acceptable error, and target proportion of stations attaining it. Compare same-support curves separately from full-community trait coverage and sampling selection; a smoother species-assigned distribution does not imply better characterization of real intraspecific variation. Confirm unit codes and deployment register; resolve earthworm complexes and BETSI unit provenance; examine possible stage/sex/phenology bias. These are exploratory curves conditional on supplied records, not a power analysis or universal sampling recommendation.

## Scale-sensitivity follow-up

After the main run, execute:

```bash
Rscript --vanilla R/scale_sensitivity.R /path/to/ALTI-TRAITS-fauna ./outputs
```

This reuses the same preparation file and recalculates the normalization of all
reported distance and quantile errors on the observed individual log-mass IQR.
S1 and S2 retain their native log-mass differences; S3 log differences are
multiplied by the estimated log-log slope (fit on species with at least five
observations). This is an allometry-based normalization diagnostic, not a fully
validated conversion of length to mass. The slope is fitted on the reference
species, not held out in this sensitivity; see the independent LOSO-species
calibration diagnostic for predictive checks. Absolute offsets are not inferred.
It does not recompute threshold-success fractions, which are deliberately
omitted in these scaled tables. See scale_audit.csv, the three
mass_scale_sensitivity tables and figure 03. Strong sensitivity to the
normalization is a warning against comparing the original curves naively.

## Developer checks

From the repository root, run the synthetic end-to-end test (no research data required):

```bash
Rscript --vanilla L3_SamplingDesign/tests/smoke.R
```

The test constructs and deletes temporary fictional data with the required schema,
runs the analytical scripts and checks key output invariants. It checks pipeline
execution, not ecological validity or the completeness of real-world taxonomy.

## Next steps

- Confirm deployment/validity metadata and harmonise atypical trap identifiers.
- Review ambiguous earthworm synonym complexes and the unit, sex and life-stage provenance of BETSI records.
- Diagnose measured-subset selection versus the full captured community, especially in 2025.
- Compare location, spread, tails and distribution shape separately on defined common support;
  choose biologically justified error tolerances and target proportions of sites before issuing sampling recommendations.
- Add other taxonomic groups only after validating their respective measurement and sampling schemas.

## Intermediate community and trait coverage

Run independently of the distribution curves (same input schema):

```bash
Rscript --vanilla R/intermediate_coverage.R /path/to/ALTI-TRAITS-fauna ./outputs
```

This separates three questions:

- **Taxonomic completeness relative to observed full effort:** fraction of
  identified reference taxa recovered and fraction of identified reference
  abundance belonging to those detected taxa. These reach one at full effort by
  definition, and are not estimates of unknown species richness.
- **Estimated incidence sample coverage:** coverage estimated with unit
  incidences (single-unit and double-unit taxa; Chao–Jost formula, checked
  against iNEXT DataInfo when iNEXT is installed). Not evaluated for one unit.
  With few replicates or spatial heterogeneity the estimator can be uncertain.
- **Trait availability:** share of identified species and counted abundance
  having directly measured individual mass, empirical species values, or
  BETSI traits. Separate BETSI mass versus length for carabids. Only beetle
  counted abundance has a directly interpretable fraction individually
  weighed; earthworm records for counts and weights are separate.

The coverage curves use all positive counts, not only weighed individuals. The primary reference is six units for both campaigns; the ten-unit extension uses all ten units for that protocol.
Sites require positive count records at every nominal unit and at least one
identified taxon overall; the pool can differ from the trait-distribution
pool. Unknown taxa contribute to counted-abundance trait availability but
are excluded from taxonomic richness and reference-abundance recovery.
Sampling uses the common paired-draw helper with the same site-year seed and six-unit reference as the distribution curves when their site support overlaps. The curves
summarize median across subsets, then median and IQR across eligible sites.
They are conditional on count-complete observed units, not confirmation of
deployment or unobserved species occupancy.

The three new tables (`intermediate_trait_availability`,
`intermediate_coverage_pool`, `intermediate_coverage_curves`) and figures
04–06 report these intermediate diagnostics. Figure 08 and intermediate_coverage_10trap_sensitivity retain the additional ten-trap comparison. Integrate with distribution
curves only after comparing their respective site pools and denominators.

### Detection modelling follow-up

A repeated-detection occupancy model can extend the observational curves:
separate occurrence and detection by species, estimate detection under
alternative trap effort, and investigate dependence of detection on body
dimension. Fit/validate against correctly recorded sampling effort and
non-detections, distinguish lost/unrecorded traps from observed zeros, and
allow species-specific detectability plus site/season/method covariates.
Check independence of within-site units and whether occurrence assumptions
hold. Occupancy-corrected presence distributions answer a different
question from abundance-weighted or individual body-mass distributions;
do not reweight individual masses using occupancy probabilities alone.
No occupancy model is fitted by this diagnostic script.

## Detection pilot — pooled RMQS Carabidae (2024–2025)

Run independently, preferably in a fresh private output directory:

```bash
Rscript --vanilla R/detection.R /path/to/ALTI-TRAITS-fauna ./detection_outputs
Rscript --vanilla tests/detection_smoke.R
```

Requires unmarked in addition to the existing L3 dependencies. This extends
Prunot et al. (2026), *Imperfect detection and sampling effort shape ground
beetle (Carabidae) diversity indicators in large-scale monitoring*, Ecological
Indicators 190, 115220. It differs from that protocol comparison: we use each
individual numbered pitfall trap as a spatial replicate rather than treating
nested 2-, 4-, 6-, 8- and 10-trap aggregations as independent observations.
No GPD data or cross-method interception length is modelled here.

**Critical limitation:** the current carabid file is a positive-capture table,
not a verified trap-deployment/recovery register. We only assign a zero to a
focal species when another positive carabid count establishes that the trap
was represented. Unrepresented traps remain NA; wholly unrepresented
stations cannot enter this analysis. Even represented traps may have incomplete
effort or taxonomic identification. Consequently these are provisional,
capture-conditioned detection estimates, not absolute field detectability.
The main pool requires all nominal numbers to be represented (6 in 2024,
10 in 2025). A sensitivity includes all site-years with >=2 represented units.
Neither pool is an unbiased sample of deployed traps. The main pool can be
enriched for highly productive sites. Replace the inferred mask with verified
trap-level recovery/usability and actual exposure records before interpreting
absolute detection estimates or recommending effort.

- Site-year dates from capture records require one valid start/end pair within
  the campaign year and duration 1–60 d (screen for gross date anomalies, not
  independent validation). Date-incomplete/conflicting or implausible records
  excluded from the models, audited by year. The modelled pool may differ
  from the trait-resampling pool. Year and centered DOY are occupancy covariates.
  Main detection probability per represented trap is constant within species;
  sensitivity lets log(duration/28 d) or campaign (2024 reference) enter p.
  These alternatives estimate p at 28 d and in 2024 respectively, not
  identical estimands. Spatial replicates require conditional independence
  and site-level availability throughout the sampling period; activity,
  microhabitat, heterogeneous density and trap spacing can violate this.
- Species-level unmarked::occu fits; primary threshold >=7 observed
  station-years, >=2 with multiple positive traps, and positive-definite
  finite coefficient covariance, optimizer convergence, bounded detection
  intercept and SE. Report candidates, rejected/unstable fits and alternative
  thresholds >=5 and >=10. The stability rules are pragmatic diagnostics,
  not proof of good fit. Species with insufficient records are not assigned
  estimated p. No zero history is inferred for sites outside the positive
  capture table.
- Within-species cumulative detection = 1-(1-p)^k, conditional on comparable
  independent represented traps. It is not a prediction of true assemblage
  richness or a proof that ten traps exhaust diversity. The p quartiles
  describe heterogeneity across retained species, not confidence intervals.
- Species logit detection estimates are related separately to log2(BETSI
  length) and log2(empirical mean mass, >=5 eligible individuals) via Gaussian
  random-effects meta-regression (REML between-species variance, inverse total
  variance, conservative modified Knapp–Hartung t intervals). Coefficient
  is log-odds change per doubling of the trait. Empirical mass and length
  have different dimensions; do not compare their doubling slopes directly.
  Sensitivity checks the same species across the two site pools as well as
  alternate frequency thresholds and detection covariates. First-stage
  ecological dependence across species and phylogeny are not modelled;
  interpret inference as exploratory. Neither p nor its trait regression
  is individual capture probability, and missing BETSI traits are not imputed.
- Observed directional bias is an additional exploratory resampling diagnostic
  using the same common measured-individual support, reference draws, and
  six-trap matched design as the L3 distribution analyses (ten-trap sensitivity
  also produced as a table). It reports geometric mean trait relative to
  the paired reference, aggregating across draws then station-years. A
  ratio of one at the reference is mechanical. Also report the median absolute
  multiplicative deviation across draws and the fraction within a factor of
  1.10 (illustrative, not a validated biological tolerance; empty draws count
  as failures). For comparing scenarios, the figure and mass-equivalent
  columns multiply BETSI log deviations by the pooled calibration slope;
  native values are retained. This is diagnostic scaling, not validated mass
  conversion. This is NOT a correction
  of individual masses or activity-density based on species detectability.
  Incidence-weighted occupancy spectra and abundance-weighted distributions
  are different estimands; never use 1/p for species occupancy to correct
  individual mass distributions.

Outputs (private, outside Git): detection_pool_audit, detection_duration_audit,
detection_species_fits, detection_fit_audit, detection_model_coverage,
detection_cumulative_summary, detection_species_cumulative,
detection_trait_meta_regression, detection_trait_prediction,
detection_trait_effort, detection_matched_species_meta,
detection_matched_species_effort and detection_observed_size_shift; figures
09–12, input MD5 and sessionInfo. No raw station histories or identifiers
are exported. The synthetic test checks correct NA and focal-species coding,
cumulative probability, recovery of simulated p and random-effects meta slope.
