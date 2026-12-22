# ALTI-TRAITS — L3 Sampling Design, pilot V1

## Objective and reproducibility

Compare convergence of distributions of community body dimensions with number of sampling units (pitfall traps or earthworm monoliths) and number of measured individuals. Three representations use exactly the same measured individuals for the main comparison:

- S1: measured positive individual mass; carabid mass in mg as named in input; earthworm mass measured after ethanol preservation (#Vers2022; normally grams, confirm units in metadata).
- S2: arithmetic mean mass per observed species (for V3 earthworms, the published analytical taxon, potentially subspecific), estimated once for the pooled RMQS 2024–2025 carabid dataset and separately for earthworms, using all eligible individual masses, including incomplete sites. This removes observed intraspecific variation. Leave-one-site-out estimates are a separate sensitivity diagnostic.
- S3: species-level BETSI Body_length for carabids, the BETSI field Fresh_body_weight for earthworms (Bouché source, formalin-preserved animals per project owner). The field name does not imply comparable fresh mass. Native trait scales; length is not biomass, and ethanol/formalin masses are not directly interchangeable. BETSI values = mean of distinct numeric values within each reference, then an unweighted mean of source means. For Bouché this is a central value of reported entries, potentially range bounds, not necessarily a measured arithmetic mean. No automatic fuzzy matching or imputation.

Length is the proposed body-dimension proxy for future Isopoda/Diplopoda. The current archive does not contain their individual-level datasets. Extension requires checking trait names, taxonomy, measurement units, sex/stage, and sampling-unit design.

Requires R >= 4.3, data.table, ggplot2 (tested with R 4.5.3, data.table 1.18.6.1 and ggplot2 4.0.5 in QuantEco-R). Run from this directory:

```bash
Rscript --vanilla R/run.R /path/to/ALTI-TRAITS-fauna ./outputs
```

First argument points to unzipped private data project with original directory structure. BETSI dump is used. **Prefer the V3 published #Vers2022 input pair documented below.** If both published files are absent, legacy processed earthworm RDS files remain supported for reproducing earlier results; one missing published file is an error. Original inputs are never modified. Input MD5 checksums and R session details are written on success. Use a fresh output directory for each run. Seed 20261221. The repository contains code and documentation only. Keep the input datasets and generated outputs outside Git until their publication has been approved; derived tables include unpublished empirical species means and coverage counts.

## Design, support and limitations

1. Carabidae: one pooled RMQS 2024–2025 dataset, Pitfall method only, nominal units 6 and 10 (PB1..PB6 / PB1..PB10). Site-year is the sampling entity; year and nominal effort are retained as protocol metadata. Repeated station labels across campaigns are kept separate; the overlap audit does not establish physical station identity. Trim whitespace from code suffixes; do not reinterpret alternative labels (BA, GB or impossible PB numbers) without deployment register. Station labels checked against ID prefixes. Require all nominal numbered units to appear in capture file; this does not prove complete deployment or valid trap effort and excludes sites with possibly empty traps. The 2025 sample includes many unweighed individuals. Pooled mass or abundance not equal to one excluded from S1. Captured abundance includes valid numeric counts even if unweighed.
2. Earthworms: **V2 supersedes the earlier six-positive-label restriction.**
   The project owner confirmed six 25 × 25 cm monoliths at every quantitative #Vers2022 station; where quantitative sampling was impossible the station was sampled qualitatively instead. No pooling or pairing of the two methods. Use a six-unit registry independent of positive records for fully allocated quantitative sites. Counts and individual mass records are separate streams; retain unallocated positive records in station-level totals and empirical species reference, but not spatial effort resampling. Shared adult/subadult curves require both count and mass allocation; no random allocation of missing replicate IDs. For count curves, additionally flag monoliths with fewer counted adults than measured adults (do not fill missing counts using masses). Whole individuals of all stages except cocoons form a separate taxonomic population; adult/subadult entire individuals with positive individual masses form the phenotype population, no pooled juvenile weights or fragments. VERS2022 crosswalk used; subspecies records accepted only where observed binomial maps to one analysis taxon. Ambiguous complexes remain unassigned to external traits. Common support remains selective; see review diagnostics. This is a distinction between the two record streams, not a reconstruction of true abundances.
3. Support: measured includes S1/S2 on identified, measured positive-mass records; common additionally requires BETSI value. Each row represents a measured individual; species means implicitly abundance-weighted through repeated individuals. Full observed trait coverage reported separately on captured abundance with available traits; main comparison is not reconstruction of unweighed individuals. Sites with zero eligible trait observations are counted in pool audit but not convergence curve.
4. Effort: the primary pooled curve uses a six-unit reference for every site-year. With exactly six nominal units, enumerate k-unit subsets up to 100, otherwise sample 100. In the ten-unit protocol, generate 100 uniform permutations of six of ten units, use the same reference for every k within a draw and the first k units as a nested subset; same draws for each scenario, scope and intermediate coverage where site support overlaps. This avoids changing the site-year population with k, or comparing six-unit errors against mixed six- and ten-unit denominators. Do not equate observed maximum effort with ecological truth. Use all ten units in a conditional sensitivity for the ten-unit campaign, with the same pooled empirical traits and scales. This is not a second primary dataset. Empty eligible subsets/references are invalid, not zeros. The count of eligible observations in the six-unit reference is summarized across draws; the min20 diagnostic uses its median.
5. Individual effort: select 5, 10, 15, 20, 25, 30 measured individuals without replacement, 100 replicates each. Fixed sites with at least 30 eligible individuals at full available extent (six or ten units); this is a measured-individual, not spatial-effort, comparison. Measurement-effort curve conditional on caught/eligible individuals, not a trap-based field sampling curve.
6. Distance: exact first Wasserstein distance on natural-log traits, divided by pooled cohort-and-scenario log-trait IQR for dimensionless convergence. Report site medians across draws, then median and 25th/75th percentiles across sites. Quantile and IQR errors likewise scaled; median_mean_log_error is mean-log error, not arithmetic CWM error. Equal weight per site-year (or site for earthworms). These are descriptive estimates, not independent-sample inference; check unique physical station IDs before inference for revisited sites. The 0.1 benchmark is illustrative (not validated); success fraction counts empty subsets as failures. Sensitivity with at least 20 eligible individuals at full extent helps diagnose optimistic distances at tiny sample sizes.
7. Fidelity vs S1: separately, pooled-median-and-IQR standardized log distributions and site median rank agreement at full available extent (six or ten units). These preserve relative trait positions but do not test equality of absolute masses. LOSO empirical diagnostic excludes focal-site individuals, reports support from elsewhere. Allometric diagnostic: species-level regression log(empirical mean mass) on log(BETSI value), at least five measured individuals per species; leave-one-species-out predictions. Calibration tests association, not equivalence. No allometric transformation is used in S3, as BETSI units and source/stage comparability are not fully verified in export. For earthworms this is a statistical scale sensitivity, not a calibration of ethanol to formalin weights; preservation-dependent shifts are not identified by these data. Cross-validation assesses prediction to held-out species, not prediction of within-species variability.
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

The coverage curves use positive counts, not only weighed individuals (adult/subadult counts in the shared Earthworms module; separate all-stage extension below). The primary reference is six units for both campaigns; the ten-unit extension uses all ten units for that protocol.
Carabid sites require positive count records at every nominal unit.
For #Vers2022, all six quantitative units were completed; zero adult counts
are permitted in a monolith only when the count and mass streams are fully
allocated and no observed adult mass count exceeds its corresponding
adult count. Both groups require at least one identified taxon for relative
richness recovery; the pool can differ from the distribution pool. Unknown taxa contribute to counted-abundance trait availability but
are excluded from taxonomic richness and reference-abundance recovery.
Sampling uses the common paired-draw helper with the same site-year seed and six-unit reference as the distribution curves when their site support overlaps. The curves summarize median across subsets, then median and IQR across eligible sites.
Carabid results remain conditional on count-complete observed units; earthworm
results use the confirmed quantitative protocol and the allocation/consistency
screen. Neither implies complete ecological detection.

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

## Earthworm extension V2 — allocation, ontogeny and within-population weighing

Project-owner confirmations: all quantitative stations used six monoliths of
25 × 25 cm (nominal sampled surface 0.375 m² per station); where quantitative
sampling could not be done, qualitative sampling was performed. Individual
#Vers2022 weights were obtained under one ethanol-preserved weighing protocol
(normally grams; the supplied table has no explicit unit metadata). Bouché
weighed formalin-preserved animals. The preservation contrast is confounded
with source, period, and population, so no direct raw-weight comparison,
conversion factor, or pooling of historical and observed weights is justified.
Qualitative samples are a completely separate dataset; no proximity matching
or incorporation of their records into quantitative empirical species means.

The common preparation constructs a six-unit register for existing quantitative
station IDs, not for unreported stations, with observed label counts and
separate allocation masks. Confirmed deployment does not solve positive records
without a replicate number. The shared L3 phenotype curves use joint
count/mass-allocated sites; the count curves also exclude contradictory units
where adult measured records exceed counted individuals. Adult count recovery
uses only identified taxa; missing identification is not interpreted as species
absence. Sites without focal individuals are represented in eligibility audits
and all-stage extension valid-draw rates, not assigned a zero trait distribution.
No count record is fabricated from a mass record. Retain all eligible
quantitative masses (including unallocated units) for reference means and
within-population phenotypic analyses; no qualitative data enter those means.

The direct-name BETSI match column in earthworm_betsi_review.csv is **for
expert review only**; even exact spellings may represent differing taxonomic
concepts. Candidate analysis names and support counts prioritize ambiguous
complexes by their contribution to counts and measurements. Do not select one
subspecies, impute a genus mean, or compute an infraspecific mixture without
documented taxonomic decisions. The strict mapping remains unchanged.

Run the additional diagnostics after the shared analysis (or independently
with the same inputs):

```bash
Rscript --vanilla R/earthworm_diagnostics.R /path/to/ALTI-TRAITS-fauna ./outputs
Rscript --vanilla tests/earthworm_units_smoke.R
```

- earthworm_unit_audit_v2 / earthworm_mass_audit: site and positive-record
  allocation/consistency counts. Joint allocated sites can have fewer than
  six positive raw labels; unresolved monolith IDs are a different issue
  from true zero counts. Coverage tables keep count and mass totals separate.
- earthworm_count_population_pool / earthworm_stage_count_coverage /
  earthworm_count_effort_by_stage: separate all-whole-individuals (exclude
  cocoons and fragments; retain juveniles and unknown stage) and adult/subadult
  count streams. Site cohorts can differ; comparisons of curves across stages
  are descriptive, not a paired stage effect. Each group uses its own
  count allocation and adult mass contradiction screen. Full six-unit
  reference; enumerate every subset; actual zero sampled units can enter.
  Relative richness/abundance use named taxa only; count-fraction denominator
  includes unidentified individuals. Estimated incidence coverage undefined
  for one unit or zero incidences. Report valid-site counts and probability
  of capturing any individual / identified taxon.
- earthworm_counts_by_method_stage / earthworm_masses_by_method_stage:
  independent descriptive tables. Qualitative and quantitative records are
  **never merged**, not even for empirical reference values. No comparative
  method effect is inferred from unpaired stations.
- earthworm_log_mass_partition: exact descriptive variance partition of
  quantitative, identified, individual log ethanol masses (adults/subadults),
  species > stage within species > station within species/stage > residual.
  Uses all eligible measured individuals, including masses with missing
  monolith ID. Order-dependent, sample-weighted, and not an unbiased estimate
  of random variance components: sparse strata can inflate the between-strata
  component. No juvenile pooled masses.
- earthworm_within_population_measurement_effort: sample without replacement
  within site × species or site × species × stage, 100 draws; fixed strata
  with >=10 or >=20 observed measurements, separately. Median absolute
  log-geometric-mean error expressed as a multiplicative factor, absolute log
  IQR error, W1 / pooled log-mass IQR and illustrative factor 1.10 attainment.
  Equal weight per eligible stratum, not per species or station. No inference
  for strata with fewer than the threshold. Full observed stratum (not an
  infinitely sampled population) is the comparator.
- Figures VDT01–03 summarize these diagnostics. All derived results are private.

The quantitative station- and replicate-level analysis should be reported
separately from qualitative samples. A monolith-level occupancy model would
describe spatial occurrence/availability and detection conditional on the
soil volume and sampling/identification protocol, not the same estimand as
pitfall trap activity-density. No worm occupancy model is adjusted by this
extension. Validate taxonomic complexes and confirm the raw mass unit and
actual protocol metadata before making absolute body-mass claims.

## Earthworm extension V3 — use Gérard et al. (2025) published data

The published data paper is Gérard et al., *Ecology* 106, e70109,
https://doi.org/10.1002/ecy.70109; associated dataset
https://doi.org/10.5281/zenodo.14990041. User-supplied copies of the original
assemblage and station files are the preferred V3 inputs. Place both files at:

```
data/external/earthworms/published/VERS2022_assemblages.csv
data/external/earthworms/published/VERS2022_stations.csv
data/external/betsi/full_dump/VERS2022_taxonomy.csv
```

No raw or published dataset bytes are distributed in this code repository.
The original supplied taxonomy table is joined by `original_id_taxon` and
the authors' `name_for_analysis` retained verbatim (infraspecific names
remain distinct). Unknown/species-indeterminate individuals are not given
a species identity. The abbreviated label is checked but is not a join key.
S2 and S3 now use the same published analytical taxonomic units; "species"
in generic figure labels and column names denotes these units for earthworms,
not the number of unique biological binomials.

The database includes historical Bouché and contemporary Vers2022 rows.
The common analysis uses only contemporary quantitative observations.
Station data are joined by both source and station identifier. Replicate
prefix matches the station/source. A record is quantitative when the
replicate suffix is 1–6, NA or allsix and sample_area is 0.0625 m²; Q with
missing area is qualitative. Numbered or aggregate quantitative records
at a station declared qualitative-only are quarantined. Quantitative-declared
stations with no quantitative records are not treated as six empty monoliths.
Q records are kept separate even if a station has both methods; these are
never pooled in empirical means, count curves or resampling. Quantitative
positive records not allocated to numbered units are retained in phenotype
reference estimates but excluded from spatial subsampling via the V2 registry.
Entire adult/subadult counts are the main analysis; only positive body_mass
records with abundance exactly one are individual measurements (a row index
is a technical identifier, not a published individual ID). Juveniles are
excluded from main analyses; historical tables on all stages retained as QC.
No relationship between original record counts and earlier cleaned-RDS
counts is assumed. The V3 coverage denominator and taxonomic resolution
differ from V2, so the change in coverage is not a paired experiment.

BETSI mapping: normalize documented aliases in Bouché, Drilobase, Qiu &
Bouché and Misirlioglu fields, requiring a unique analysis target; explicit
gender spelling variant alternisetosa/alternisetosus is limited to the
validated t_068 row. An unmatched species-level binomial may fall back only
to a single target for that Drilobase binomial. An unmatched nominotypical
subspecies can fall back only if the corresponding binomial has a unique
target that the reference treats at species rank. Exact ambiguous aliases
are not forced even when other mappings might be plausible. No values are
borrowed from another species/subspecies or genus. These are historical BETSI
trait entries, not necessarily weighted individual arithmetic means; no
ethanol/formalin conversion. Do not equate body-mass coverage and sample
coverage.

V3 audit outputs: earthworm_published_protocol_audit,
earthworm_published_station_audit, earthworm_published_taxonomy_audit,
earthworm_published_taxon_counts, earthworm_published_betsi_alias_audit.
The latter documents candidate names and the applied match rule per source
taxon. Unresolved or trait-absent analytical taxa are exposed in
earthworm_betsi_review. Input MD5 now includes whichever worm files were
actually used. The existing synthetic smoke test exercises the published-ID
route by default, including a separate Q record at a mixed-method station;
set ALTI_TEST_LEGACY=1 to exercise V2. Nothing changes the RMQS carabid
preparation or resampling design.

## VDT spatial occurrence / availability pilot

```bash
Rscript --vanilla R/earthworm_detection.R /path/to/ALTI-TRAITS-fauna ./outputs
Rscript --vanilla tests/earthworm_detection_smoke.R
```

This extension requires the V3 published inputs. It uses six monoliths at
every station with complete allocation of adult/subadult counts and masses
and consistent count/measurement evidence, including stations with zero
observed adults. Unknown taxonomic records do not become detections of a named
taxon. A positive history is based on any counted entire adult/subadult
assigned to the published analytical taxon, whether weighed or not.
No qualitative sample or juvenile enters this analysis.

The main constant single-season model has site occupancy psi and per-monolith
encounter probability p conditional on site occupancy. Its likelihood is
exact for exchangeable, conditionally independent spatial replicates, with
zero history probability (1-psi)+psi*(1-p)^6 and positive history probability
psi*p^r*(1-p)^(6-r). A monolith is a destructive spatial subsample: this p
combines local spatial availability, aggregation, sampling and identification,
not repeated detection of the same individual or true extraction efficiency.
We do not infer abundance, correct individual distributions by inverse p, or
assert that six monoliths are independent. Treat model-based p as a pilot,
conditional on station-level state and the assumptions above.

Candidate taxa observed in >=5 stations, with >=2 repeated-positive stations;
primary summary requires >=7 detected stations. Quasi-boundary or unstable
Hessian/SE fits are reported, not forced estimates. Sensitivity models on the
same metadata-complete autumn (Oct-Dec) and spring (Feb-May) pool compare
the constant model, psi~forest+altitude+spring with constant p, and the same
state model with p~spring. Require >=10 observed sites for covariate models.
Forest is the EUNIS level-1 G category; altitude is centered and scaled
by pooled IQR. These restricted exploratory covariates are not meant to
establish causal habitat or seasonal effects. Seasonal p intercept refers
to autumn; exclude seasonal fit from constant-p meta-regression. State and
matched constant models use the same sites but selection into stable fits
may differ. Results at thresholds 5, 7, and 10 reported as sensitivities.

Cumulative model probability is 1-(1-p)^k. Compare it to recovery after
subsampling the observed six-monolith positive stations, via 1-C(6-r,k)/C(6,k).
The latter is conditional on detection at full effort, not the same estimand
as occupancy-conditional availability; at k=6 it is 1 by definition.
Compare observed repeat frequency among positive histories against the
model's truncated binomial repeat fraction as a descriptive diagnostic,
not a formal test of spatial independence. Report effect coverage by counted
abundance. Separate logit-scale REML random effects regressions test whether
p varies with a doubling of taxon mean observed adult mass or BETSI weight;
empirical taxon means require >=5 masses. These are exploratory associations
across selected taxa, not individual-size detection probabilities; do not
compare absolute historical/formalin to contemporary/ethanol masses.

Finally, compute signed geometric-mean log-trait shifts and median absolute
shift on all eligible common S1/S2/S3 measured individuals, compared to the
six-monolith reference, enumerating all k-subsets. Include empty draws in
the probability of meeting an illustrative factor 1.10 tolerance, but not
in conditional median shift. This is a measurement-plus-spatial-effort
diagnostic, not model-based correction. Figures VDT04–06 and all vdt_detection
or vdt_observed_size_shift tables summarize the pilot, no site identifiers
or histories exported. Synthetic test checks recovery of known p and psi,
seasonal p association, and exact observed-subset recovery.

Heterogeneity sensitivity (same sites and candidate taxa):
```bash
Rscript --vanilla R/earthworm_detection_heterogeneity.R /path/to/ALTI-TRAITS-fauna ./outputs
```
For occupied sites, let availability vary as a beta-distributed probability,
producing an exchangeable beta-binomial count of positive monoliths and
within-site correlation rho. Estimate psi, mean p and rho jointly, compare
AIC with the constant-binomial occupancy model (both count likelihoods).
Cumulative availability integrates 1-(1-p)^k over that beta distribution.
Only interior fits with positive-definite Hessian and nonextreme logit
standard errors are plotted; near-boundary and weakly identified fits
remain in the audit. This is a sensitivity to unobserved between-station
heterogeneity, not a validated mechanistic model of spatial aggregation.
Six monoliths may not identify psi, mean p and rho separately; do not
substitute weak/boundary estimates for the primary point estimates.
Compare the same stable taxa and report how selective that subset is.
The sensitivity script independently reads the V3 files and reuses the
exact published-record and unit preparation functions without reading
RMQS or BETSI, since trait information is unnecessary for this model.

### Cross-taxon synthesis (carabids / adult earthworms)

After the full V3 and carabid detection runs, compare their aggregate output
tables without rerunning the expensive resampling:

```bash
Rscript --vanilla tests/comparison_smoke.R
Rscript --vanilla R/compare_groups.R /private/v3/tables /private/carabid_detection/tables /private/comparison [ /private/all_clean_sp.csv ] [ /private/betsi_all.csv ]
```

The optional fourth argument is the RMQS/ORCHAMP semicolon-delimited register
of identified specimens, encoded Latin-1. Only RMQS Isopoda and Diplopoda
records are audited; positive station and sample counts are not sampling frame
denominators. Do not equate missing group records with confirmed absences.
The register has taxon counts but no individual body measurements. The optional
fifth argument is the BETSI dump: audit positive numeric Body_length at Species
rank using exact binomial matches, within group; report coverage among identified
individuals and all counted individuals separately. This is a conservative
coverage screen, not synonym resolution or assignment of final trait values. The audit
counts species-level abundance separately, without treating genus-only
determinations as species or fabricating BETSI values. Before S3 analysis,
verify group-specific protocol completeness/identification progress and map
accepted names to BETSI body length; S1 and S2 require individual measurements.

Common6 is a six-unit observed reference (pitfall traps vs destructive
monoliths): equivalent unit counts are neither equivalent cost nor equivalent
ecological effort. Coverage curves use the count-analysis pool; trait curves
use matched measured S1/S2/S3 records, with a second view restricted to sites
with >=20 common reference individuals. Use the same native log-trait IQR
normalization as the V3 curves and show the observed-log-mass-IQR/slope
sensitivity separately (not a calibrated mass distribution). Do not carry
the native 0.1 threshold probabilities into the rescaled distances. The
individual curves condition on sites with >=30 common measured individuals
and resample within observed captures; they do not estimate a per-species
measurement target or capture probability.

Illustrative decision criteria: median recovery of 90% observed richness,
95% of reference abundance attributable to detected taxa, 90% estimated
incidence coverage, and 80% of draws achieving native normalized W1 <= 0.1.
An absent first_k_before6 means the target was not reached before full
observed effort, not that six units suffice. Full recovery and zero W1 at
six are structural (conditional on valid reference); coverage is not.
Thresholds are adjustable scientific design choices, not validated
ecological standards. The separate detection curves describe different
group-specific model estimands; beta-binomial heterogeneity sensitivity is
currently only available for adult earthworms, not matched for carabids.
All comparison outputs are aggregate and must stay private until authorized.

### S3 on recorded abundance, not restricted to weighed individuals

Run after V3 (the older ten-trap measured-support aggregate tables must be
available). This third analysis answers a different question from the S1/S2/S3
common measured support: how precisely can the distribution of **external
species-level trait values weighted by recorded abundance** be characterized?
It is not the distribution of true individual body sizes.

```bash
Rscript --vanilla tests/s3_capture_smoke.R
RMQS_GROUP_REGISTRY=/private/all_clean_sp.csv \
V3_TABLES=/private/v3/tables \
Rscript --vanilla R/s3_capture.R /private/ALTI-TRAITS-fauna /private/s3_run
```

The two arguments and V3 preparation remain unchanged. The new aggregate
outputs are in `/private/s3_run/s3/` (the preparation also writes auxiliary
tables outside that folder). For carabids and adult earthworms the exact V3
eligible counted pools are reused, **not** the common mass-measured support.
For carabids the observed units must have positive count records; for VDT use
the explicitly eligible adult monolith count stream. For isopods and diplopods,
use the RMQS rows of the supplied register and strict species-level positive
numeric BETSI Body_length. Equal weight per distinct textual source after
deduplicating identical source/trait values; no guessed synonym or genus-level
imputation. BETSI values use the same canonical numeric trait convention as
V3. No new individual measurement data are supplied by the register.

The register uses four- and two-digit year codes as well as city spelling and
space variants, so identify units by year × numeric station ID × method ×
replicate, cross-check all four fields against the sample code, and never
count code aliases as extra units. Require *all* nominal unit indices to be
represented, no unusable/error units and no contradictory EMPTY + fauna
markers. Exclude station-methods with repeated target-group collection IDs
or invalid target count/code; no arbitrary choice of duplicate. Group-positive
stations are retained even if no exact species trait is available, so they
contribute to invalid-draw probabilities. Non-recorded taxa in an otherwise
valid unit are treated as zero **only as a provisional reconstruction of the
recorded assemblage**. The multi-group register does not establish that the
target group was completely processed, so these are conditional exploratory
curves, not verified zeros, occupancy, or unbiased detection probability.
Do not infer absences or a complete species list from the register. Analysis
is restricted to Barber and hand sorting, with diplopods in 2024 only pending
2025 processing confirmation. Explicitly audit all years/methods even if not
analysed. Species-level trait distributions use all recorded stages for the
new arthropods; VDT remains adult counts only. Unidentified individuals and
unmatched species remain in the coverage denominator, never assigned a trait.

Use six-unit observed references (2025 ten-trap sites receive uniformly
sampled six-unit reference draws) plus a separate ten-trap sensitivity on
sites with all ten units. Resample without replacement, using existing
`design_draws` (all combinations when <=100, otherwise seeded subsets).
W1 is computed on abundance-weighted log trait distributions by integrating
absolute empirical CDF differences over distinct trait values. Normalize by
fixed abundance-weighted log-trait IQR per group/method (all eligible
counted captures, both years where applicable). A zero or nonfinite IQR
precludes normalized inference. Do not compare absolute mass to length.
Report median W1, interquartile spread, draw validity, mean probability of
hitting native W1 <=0.10 (including no-trait draws as failures), species
richness recovery, reference abundance of detected identified taxa (not the
fraction of individuals actually captured), estimated incidence coverage,
fraction of counts with external traits and probability of >=20 matched
individuals. Site summaries are equally weighted, not dominated by large
captures. Richness and incidence estimands condition on valid denominators;
W1 and trait fraction are conditional on nonempty relevant distributions.
Decision grid illustrates thresholds 90% richness, 95% reference abundance,
90% incidence coverage, 80% probability of W1 <=0.10, before reference
effort. A missing threshold effort is not a claim that the full reference
suffices; perfect recovery at full effort is tautological. Keep annual
sensitivity and ten-trap measured-support analysis separate. The latter is
read unchanged from V3 outputs. These metrics guide discussion, not validated
ecological standards or equal-cost comparisons. All results remain private.

For the two new arthropod groups, also report the fraction of complete nominal
references containing zero/one distinct external trait values and the
fraction with >=20 matched individuals, by group/year/method. A conditional
median W1 of zero or estimated incidence coverage of one in extremely sparse
assemblages does not demonstrate adequate trait or inventory characterization.
Use the diagnostic alongside success probability and yield; do not make a
sampling recommendation from convergence of degenerate distributions.
The figures can be regenerated independently:
```bash
Rscript --vanilla R/s3_capture_figures.R /private/s3_run/s3
```

### Paired complementarity of RMQS collection methods

Isopods and diplopods have no individual weighing data; their analysis is
**S3 only**, with strict species-level BETSI body length. For this comparison
use the same community register for carabids as for both other groups; do
not combine its counts with the separate V3 carabid mass file or attempt a
new S1/S2. The earthworm monolith data do not share the RMQS station-method
frame and are not included. Diplopods 2025 remain excluded (processing
status unresolved). This complements, rather than replaces, the V3 curves.

```bash
Rscript --vanilla tests/method_complementarity_smoke.R
Rscript --vanilla R/method_complementarity.R /private/all_clean_sp.csv /private/betsi_all.csv /private/method_complementarity
```

Audit the same normalized RMQS year–station–method–replicate keys, including
two/four-digit years, code aliases, invalid units, contradictions, unusable
units and duplicate collection IDs; require all nominal indices. Barber
(PB): 6 units in 2024, 10 in 2025; hand sorting (TM): 6; directional
(GPD): 4 directional arms of the same trap, grouped as a **whole protocol**
(not four independent trap stations); DVAC: one reported unit, the full
protocol. Soil cores are not included in this analysis because the register
has no positive records of these three groups for that method. This is not
evidence of true absence. Ineligible station-methods are quarantined per
group. The community register still does not document completion of every
taxon × unit, so group-negative cells are *provisional zero records*,
not verified absences. Species matching uses strict accepted binomials and
species-level positive numeric BETSI Body_length, equally weighting sources
after deduplication; no imputation. Counts include recorded stages and
unidentified individuals; only recognized species have trait assignments.

For each year/group/method pair retain the **same stations** with both
nominal sets represented and eligible, including stations with no records
of the target group in either method. Report counts of all pairs, positive
in either method, identified in either, with trait in either, and both
positive. Species richness and Jaccard condition on identified union;
marginal species/trait gains condition on corresponding union-positive
denominators. Yield summaries condition on group-positive observed union.
The paired counts are collection yields, not ecological densities;
pitfall activity density, hand sorting and suction are not commensurate.
Do not infer occupancy, field absence or true community composition.

Separate decision frames: the PB+TM core in each year and, in 2025 only,
all four full methods on a fixed common set of stations. All nonempty
subsets of the reference methods are compared with the observed union on
the **same** stations in each frame. Keep the two 2025 frames separate
(different stations, not interchangeable). The full observed union is
not ecological truth, and recovery at the full set is tautological.
Record proportions attaining >=20 BETSI-assigned individuals or >=2
distinct trait values, and median recovery of identified species and trait
values. W1 is calculated on log-trait distributions of the collected
specimens only if the reference has >=2 distinct external trait values,
with group/year/frame pooled abundance-weighted log IQR. Empty selected
distributions fail the illustrative normalized W1 <=0.10 criterion;
report informative reference and valid distance counts. Test alternative
equal weighting of each method-specific normalized distribution (among
methods with trait records) versus pooled collected-specimen counts.
Neither weighting estimates community abundance; no costs are assumed or
cost-optimal recommendations made. The core-plus-GPD/DVAC comparison uses
exactly the same four-method station set and reports paired marginal gains.
Only aggregate outputs are exported; preserve their private status.

Name normalization removes parenthesized subgenus and authority text before
extracting the binomial (consistent with V3), without inferring synonyms.
In particular, eligible 2025 carabid hand-sorting lots have no species-level
identifications in this register; the recorded zero species increment must
not be interpreted as no complementarity. The pairwise gain figure masks this
contrast. For W1, always retain the raw log-length distance, and additionally
report an alternative normalization by IQR across unique matched species
(one value per species), not weighted by collected abundance. This sensitivity
is explicitly separate from the primary abundance-weighted normalization;
when the latter is zero (e.g. a dominant species), its normalized result stays
missing. Threshold probabilities from different scales are not interchangeable.
Plots can be regenerated independently from the aggregate outputs:
```bash
Rscript --vanilla R/method_complementarity_figures.R /private/method_complementarity
```

### Multi-taxon sampling decision grid

Run after the V3/comparative, S3 capture and paired-method analyses. The
input root contains the private aggregate directories
`comparative_v1`, `earthworm_v3_published/tables`,
`s3_capture_v1/s3`, and `method_complementarity_v1`.
No site or individual records are read by this synthesis.

    Rscript --vanilla tests/decision_grid_smoke.R
    Rscript --vanilla R/decision_grid.R /private/aggregate_root /private/decision_grid

The separate objectives are inventory (relative richness, represented
reference abundance, incidence coverage), distribution fidelity (probability
of normalized W1 <= 0.10 within the original scenario/scope), and yield
(proportions of positive union stations with >=20 BETSI-matched individuals
and >=2 distinct external trait values). Yield is a prerequisite, not a
proof of fidelity or a recommendation to weigh 20 individuals. S1 and S2
are limited to taxa with actual observed masses; isopods and diplopods
are S3 only. Keep the matched common support separate from the S3 count
register. Report capture and individual-measurement efforts separately.
A median recovery of 100% can be misleading in species-poor references;
read the informative-reference counts alongside recovery.

Thresholds 60%, 80%, 90% and the minimum of 10 valid sites are illustrative
screening parameters, not statistically calibrated tolerances. The
threshold table searches the first observed effort reaching each threshold
before the maximum reference effort. If none qualifies, report that rather
than calling the tautological endpoint a validated requirement. The
register-based S3 curves and new-group diagnostic remain descriptive:
their support differs from the common measured scope. In the paired
comparisons, the same group/year/frame stations are used for each subset,
not necessarily the same stations or positive denominators between taxa.
No multi-taxon score or joint success probability is inferred. Diplopods
2025 remain excluded. Method-level normalized W1 is unresolved if fewer
than 10 informative references, the primary log-IQR is zero, or fewer
than 10 valid distances; alternative-scale distances in the source grid
are not interchangeable.

Outputs 01–03: capture curves, pre-reference threshold crossings and S3
reference diagnostic. Outputs 04–07: full method-combination grid, threshold
sensitivity, marginal gains and paired Barber–hand-sorting complementarity.
Outputs 08–10: cost input, protocol cost and group/frame/objective Pareto
status. Output 11: independent individual-subsampling results; output 12:
replicate-level capture workload, output 13: separate individual mass
measurement-time template. Two plots contrast inventory, trait fidelity
and collection yield.

Costs default to missing; no cost-optimal protocol is identified without
recorded workload. To calculate costs, copy 08_cost_inputs.csv and fill
person-minutes (not clock time): per-method fixed field workload once per
station, field workload per unit, lab sorting/identification per unit.
Include deployment and retrieval for PB/GPD; GPD is one whole trap (four
arms), DVAC one complete protocol. PB+TM+GPD+DVAC uses the year-specific
nominal effort. Fixed shared travel/overheads/resources are not represented;
the linear/additive workload model needs validation, particularly if lab
time depends on yield. Do not double-count shared sorting across taxonomic
groups. The separate mass-measurement template is not part of the S3 cost.
Run with the filled table as optional third argument:

    Rscript --vanilla R/decision_grid.R /private/aggregate_root /private/decision_grid_costed /private/cost_inputs.csv

Pareto screening uses total measured person-minutes and maximizes median
richness recovery (inventory) or both yield proportions separately, within
group/year/frame. With missing cost or insufficient eligible denominator,
status remains unresolved. It is an exploratory trade-off on observed
collections, not a field optimum. Never publish the private output tables
or figures without owner approval.

### Trait-distribution robustness, higher moments and held-out S4 (V4 pilot)

Extends the V3 design without replacing the existing decision grid. The
new driver reuses the audited V3 preparation, keeps measured and count
support separate, and adds **Araneae** to the RMQS register/BETSI S3
pipeline. Diplopoda 2025 remain excluded pending processing confirmation.
Isopoda, Diplopoda and Araneae use S3 only; no individual trait values are
imputed for them. General species-level positive numeric BETSI Body_length
is matched strictly, with no silent synonym substitution or combination
of male/female-specific values. The recorded captures include stage-unresolved
individuals; assigned species trait values are not individual measurements.

    Rscript --vanilla tests/trait_robustness_smoke.R
    Rscript --vanilla tests/s3_capture_smoke.R
    Rscript --vanilla tests/method_complementarity_smoke.R
    TR_DRAWS=20 Rscript --vanilla R/trait_robustness.R /private/source_root /private/all_clean_sp.csv /private/trait_robustness

Optional environment variable TR_FDS_MASSES points to the audited private
FDS individual-mass QC export (no raw data in Git). It adds a **separate
external transfer sensitivity for carabids**, using taxa with >=5 positive
masses across >=2 project/site blocks after excluding duplicate-visible
or campaign/plot-disagreement flags; exact binomial matching only. It
compares external FDS S4 to in-domain LOSO S4 on identical RMQS species
and individual support; never merges the two training pools. The owner
confirmed comparable protocols within FDS and the 2015 morphometry
workbook, not necessarily between FDS and RMQS or #Vers2022; transfer
performance is descriptive. Earthworm FDS masses are not combined with
#Vers2022 without an explicit cross-study protocol bridge. The
morphometric workbook remains separate (uncertain individual linkage);
no fictitious mass-length conversion.

#### Design and metrics

- For each eligible station, use 20 independently drawn nested
  permutations of its available sampling units, same permutations across
  scenarios and effort. Six-unit common frame and conditional ten-unit
  frame are separate. At the maximum observed reference, self-recovery
  is tautological; the reference is not ecological truth.
- W1 and W2 are exact weighted empirical quantile/CDF distances on log
  trait; use group/scope/scenario constant pooled inverse-ECDF IQR
  (not V3 type-8 IQR). Raw log W1/W2 retained, normalized distances missing
  when IQR zero. KS is the maximum CDF gap, dimensionless. Thresholds
  W1 <= .1, W2 <= .1 and KS <= .1 are exploratory, **not equivalent
  biological tolerances**. No distribution is assumed Gaussian.
- Functional coverage: fraction of reference probability mass in occupied
  pooled log-trait decile bins, proportion of reference occupied bins
  recovered, and fraction inside selected min/max, with missing low/high
  tails. Duplicate cutpoints collapsed. These are relative recovery
  diagnostics, not ecological completeness estimates.
- Pearson skewness and kurtosis (K, not excess), empirical weighted
  moments (no sample-size bias correction). Gate moment comparisons on
  >=10 selected/target individuals and >=3 distinct values (explicit
  exploratory guardrail, not guaranteed estimation accuracy). Variance
  zero and two-level degeneracy are not interpreted as valid SKR.
  Keep signed and absolute errors, difference in Pearson gap K-S^2-1,
  Q05/Q10/Q90/Q95, median/IQR, and raw-vs-log moment sensitivity.
- SKR: fit K ~ S^2 for each resampling draw across exactly the same
  candidate/reference informative stations (>=10 pairs with variable
  S^2); report slope, intercept and delta with draw IQR and number of
  pairs. This is a paired descriptive assessment, not an ecological
  null-model test. Changing valid support by effort can affect estimates;
  report it, and do not infer ecological drivers.
- S4 primary: pooled empirical species mass distribution learned from
  **other spatial stations** only (year prefix removed for RMQS block),
  >=5 measured individuals and >=2 other station blocks; reference uses
  complete stations. Species with insufficient training excluded from the
  shared LOSO support and reported. Mixture weights are counts of *held-out
  measured* individuals by species and unit, not assumed counts of all
  captured animals, never held-out masses in training. S2_LOSO uses the
  arithmetic mass mean from precisely the same external training support.
  Compare S1, S2_LOSO and S4_LOSO to held-out S1 (common mass IQR),
  plus S4 self-convergence separately. Original S2 pooled and S3 retained
  on the original common measured support; S3 length is not equivalent to
  mass. Pooled training individuals weight abundant sampled populations
  more strongly; equal-population/gradient-conditioned sensitivity remains
  future work.
- Selection of individuals: within stations with >=30 measured individuals,
  random selection vs minimum-one-per-species stratification with
  proportional or other-station training SD priority; budget 5/10/20/30.
  Strata with unavailable/zero training SD use explicit priority multiplier
  1. Allocation priority heuristic, not a proof of Neyman optimality for
  higher moments or W1. Stratified estimators weight each selected
  individual by known stratum size / sampled stratum size. Stratification
  infeasible when n < number of taxa; compare with random only on matched
  feasible sites, and retain random infeasible cases separately. This
  assumes species and abundances in the measured reference are already
  known, not a test of unidentified captures or labor costs.
- Conditional repeat detection: positive observed taxon site-methods,
  zero-truncated binomial adjusted for number of replicated units,
  require >=7 observed positive sites and >=2 repeated sites; unstable
  boundary/SE estimates rejected. Species-level random-effects meta-
  regression on log2 BETSI trait (and S2 mass if available >=5 measures),
  sensitivity >=10 sites; OR per trait doubling. Provisional negative
  records, heterogeneous detection and activity-density remain limitations;
  this is NOT occupancy, abundance correction, individual detection, or
  a replacement for earlier occupancy models. Paired method complementarity
  includes spiders across PB/TM/GPD/DVAC; GPD/DVAC are complete protocols,
  not independent detection replicates.
- No altitude model or cross-study calibration presumed. No actual
  field/lab time data; no claim of economic optimum.

Outputs: 01–05 register/scale/LOSO support; 06–09 distribution recovery,
moment errors, paired SKR and illustrative thresholds; 10 eligible
register sites including no match; 11 selection strategy; 12–13
conditional detection audit/meta-regressions; 14–15 expanded method
complementarity; optional 16 external FDS transfer. Plots regenerated by
the driver. Run settings record the resampling count. **Only aggregate
tables and figures** in private output, no station/individual records or
unpublished results in Git. Increase Monte Carlo draws for confirmatory
analysis after checking pilot results.

Production execution: run a frozen copy of the R sources (do not edit a
script while Rscript is reading it). `TR_CHECKPOINT_DIR` optionally saves
private R workspaces at the measured, all-curves, summarized, and
detection milestones. These checkpoints may contain individual and
station records: **do not upload or commit them**. The aggregate output
includes input basenames and MD5 hashes plus R session information.

### Confirmed design decisions — 2026-12-22

- Retain both scientific objectives: community/trait-distribution
  characterization and specific recovery of skewness, kurtosis and their
  relationship (SKR). Do not require the two objectives to yield the same
  recommendation for capture or measurement effort.
- Retain **S1–S4 only**. No hybrid local/external S5. Evaluate S4 as an
  external representation of intraspecific variation, and separately
  quantify the amount of actual local measurement needed under alternative
  sampling designs. Isopoda, Diplopoda and Araneae remain S3 only.
- Species identification precedes weighing; species abundances in captured
  material are available to allocate the measurement budget. Exhaustive
  measurement of rare species and subsampling abundant species is
  operationally feasible if supported by comparisons at equal budget.
- No prespecified laboratory capacity or maximum number of individuals
  weighed per station. Estimate effort–fidelity curves over feasible
  budgets, not a purported economic optimum. Compare random,
  abundance-proportional stratified, rare-species-priority and
  training-variability-priority allocation with design weights and common
  evaluable supports. Rare-species priority and budget definitions are
  sensitivities, not a fixed biological cutoff. Keep relative and absolute
  moment errors and assess SKR separately from global distances.
- Next robustness work: more repetitions or exact subset enumeration where
  feasible, sensitivity to minimum external calibration sizes
  (5/10/20/30 individuals), and individual- versus station-balanced
  calibration. For each calibration comparison, retain both coverage loss
  and fidelity on matched support. Do not select a raw/log scale or a
  metric solely because it favors a candidate representation. These are
  planned analyses, not results from an additional run.

### Consolidated robustness design (S1–S4, 200 replicates)

`trait_robustness_consolidated.R` is a new driver, preserving the previous
pilot for reproducibility. It requires the existing R environment with
data.table, ggplot2, Rcpp and an available C++17 compiler (include the
conda environment's bin directory in PATH). It reads the same audited
inputs. Run a frozen copy of the source directory; the C++ cache is private.

    Rscript --vanilla tests/trait_robustness_consolidated_smoke.R
    TR_DRAWS=200 TR_JOINT_DRAWS=200 Rscript --vanilla R/trait_robustness_consolidated.R /private/source_root /private/all_clean_sp.csv /private/consolidated
    Rscript --vanilla R/trait_robustness_consolidated_figures.R /private/consolidated

- Capture: exact evaluation of all 63 or 1023 nonempty subsets for full
  six- or ten-unit reference stations, equally weighted within each effort.
  For six-of-ten conditional reference, use 200 independent nested
  permutations, retaining repetitions. The common-six estimand combines
  station-level medians equally; its exact vs Monte Carlo station counts
  are reported in 01a/11a. Across-station SKR needs matched draw-level
  moments, hence 200 nested random permutations even when subset-level
  recovery can be enumerated. Hold-out comparisons use the existing
  S1/S2_LOSO/S4_LOSO shared support and pooled log-mass IQR.
- The C++ kernel calculates the same exact one-dimensional empirical W1,
  W2 and KS, the same functional coverage, Pearson raw/log moments, and
  empirical inverse-ECDF quantiles. It caches the distributions per
  subset, uses double precision, and preserves actual measured n for
  moment gates (>=10 individuals and >=3 distinct trait values). Tiny
  floating-point endpoint and quantile-boundary differences are possible.
  The synthetic tests compare kernel distances/moments/coverage with the
  previous R implementation and check complete-effort recovery and empty
  distributions.
- S4 calibration: threshold >=5/10/20/30 individuals, >=2 distinct
  other spatial blocks per species. Individual-pooled versus
  equal-population probability weighting (each training spatial block
  contributes equal total probability for that species). S2_LOSO uses the
  arithmetic mass mean of the same weighted training distribution. Report
  calibration coverage, aggregate fidelity, paired station-minus-individual
  errors at each threshold (same target) and raw/log SKR. Raising an
  eligibility threshold cannot change the prediction for a species already
  eligible at all thresholds; it changes the support. The >=30 support
  is the common strict support; the threshold curves themselves use
  threshold-specific support and must not be interpreted as a causal
  effect of increasing sample size. FDS is not recoupled to RMQS; its
  separate previous transfer sensitivity remains unchanged.
- Joint capture x measurement: full observed **measured and identified**
  station mass distribution as target (not unweighed captured individuals
  or ecological truth); capture effort 2/4/6 and for ten-unit stations
  8/10. 200 nested capture draws. Absolute weighing budgets 5, 10, 20,
  30, 50, 100 and fractions 25/50/75/100% of the selected individuals.
  Cap absolute budget at available measured individuals, report actual
  n and cap attainment; censorship by availability is not a failure of
  a feasible census. Four conceptual strategies: random, proportional
  minimum-one-per-species, training-variability (other-station log-mass
  SD, fallback 1), rare-taxon census with exploratory rarity definitions
  <=2/3/5 individuals, minimum one for other taxa; allocate the remainder
  by proportional priority. If mandatory allocation exceeds the budget,
  strategy is infeasible, not silently altered. For stratification weights
  N_s/n_s use the counts in the selected capture units. Separate feasibility,
  conditional distance, unconditional illustrative success, and paired
  deltas vs random on matching draws. Also report proportional-reference
  medians on the same feasible draw support for rare/SD comparisons; compare
  aggregate medians descriptively, not as paired median deltas against
  proportional. No financial or laboratory cost model; no imposed ceiling.
  Individual subsampling is independent between budgets conditional on
  shared capture draw; curve monotonicity of finite-draw summaries is not
  guaranteed.
- Streaming SKR: accumulate paired sufficient statistics across stations,
  for each draw and effort/budget, with >=10 informative paired stations,
  >=3 distinct squared skewness values on both sides. Compute raw and log
  fits separately. Draw IQR is Monte Carlo variation, not a population
  confidence interval. At full-effort calibration there is only one
  deterministic contrast. As in the pilot, Pearson's inequality creates
  mathematical coupling; no ecological null test or causal inference.
- S3 count-register-only for Isopoda, Diplopoda and Araneae, same register
  eligibility and stage caveats as V4. The earlier conditional detection
  and method complementarity analyses remain unchanged; no automatic
  detectability correction. No S5 and no new calibration source.
- 01–02 measured capture and SKR; 03–06 calibration support, fidelity,
  matched weighting delta and SKR; 07–08 joint capture/weighing and SKR;
  09–12 register support, capture and SKR; 00 budget and strategy keys.
  Results are written cohort-by-cohort; private output contains only
  aggregates and input fingerprints, not site identifiers. Thresholds
  W1/IQR, W2/IQR, KS <=0.1 and |ΔS|<=0.25, |ΔK|<=0.5 are exploratory
  criteria; noncomputable cases remain in the denominator of success.

    Rscript --vanilla R/trait_robustness_consolidated_decision.R /private/consolidated
    TR_DRAWS=200 Rscript --vanilla R/trait_robustness_influence.R /private/source_root /private/consolidated

- 13: illustrative Pareto frontiers over capture units and nominal measurement
  budget (absolute and relative budgets separately) for success targets
  50% and 80%. All feasible nondominated combinations reported, or
  not-attained. The log-moment success conditional on an informative
  reference is separately labeled; cannot assume equivalence to overall
  success. The thresholds are not fixed biological or economical optima.
- 14: sensitivity of each observed reference SKR slope to leaving out one
  station, min/max slope, maximum leverage and Cook distance, no site
  identifiers. 15: targeted re-randomization of full-effort weighing on
  carabid ten-unit stations (30/50/100 budget, 200 draws) after leaving out
  the one or two stations with largest absolute leave-one-out change in
  raw reference slope. Report all stations first; exclusions are solely a
  leverage check, not justified removals for the primary analysis.
  Both scales evaluated on those same alternative sites. Uses new
  independently seeded measurement draws, not the exact same draws as 07–08.

For recovery after completed measured-cohort exports, `TR_REGISTER_ONLY=1`
reuses the same audited source preparation but runs only the S3 count
register and writes 09–12 (and identical input/run metadata). Do not
change source inputs between the measured and register invocations.

### Capture counts, protocol portfolios and weighing (extension)

Run the frozen-input extension after the consolidated S1–S4 analysis:

```bash
CT_DRAWS=200 Rscript R/capture_tradeoff.R \
  /private/path/ALTI-TRAITS-fauna /private/path/all_clean_sp.csv /private/output/capture_tradeoff
Rscript tests/capture_tradeoff_smoke.R
```

If stages 1–2 completed successfully, rerun only the strict measured protocol
comparison with `CT_STAGE=protocol_mass`, using the same inputs, output directory
and draw count. The resume checks all eight previous output tables, input
hashes and recorded draw counts before proceeding.

This is not a fifth scenario. It separates three estimands and retains the
previous references and stage filters. No provisional 2026 records are included.

1. **S1, capture-count vs weighing.** For every nested whole-unit subset,
   derive the total observed count from its own count stream (adult/subadult
   counts for #Vers2022; all counted carabids). Do not use the number of
   available individual masses as a synonym for captured count. Exclude from
   this joint analysis sites with positive weights exceeding counted individuals
   in any unit, invalid counts, no eligible measured reference, or unresolved
   adult count allocation. The reference is still the measured/identified
   individuals at maximum observed effort. Only these measured individuals
   can be selected for a retrospective weighing design; census at a budget
   above what is available; failures and actual budgets remain explicit.
   Post-stratify by fixed capture-count bins within station; aggregate station
   medians and frequencies with equal station weight. Capture bins pool
   different subset efforts, hence describe observed conditional performance,
   not a randomized intervention fixing the number caught.
2. **S3, equal captured N across portfolios.** Use the documented method
   registry and the same group/year/frame stations as the strict complementarity
   audit (2024/25 core, 2025 PB+GPD, 2025 full four-method frame). Sample the
   realized full portfolio at exactly N=5,10,20,30,50,100,200 *all* counted
   animals, including unidentified or unmatched animals. All portfolios use
   one random ranking of the observed union in each draw; comparisons use
   paired feasible sites at each N. A method with fewer than N collected
   individuals is infeasible, never substituted by a smaller sample. Report
   the full-frame feasibility denominators and the informative paired support.
   W1 is evaluated against the observed union, not the true community; a
   one-value reference is not informative. Species-unweighted inverse-ECDF
   IQR of log-trait is a declared S3 scale, not a fallback for a zero
   count-weighted IQR; both scales are recorded. Repeat with equal weights
   among represented methods with matched traits as a sensitivity target,
   not an ecological abundance correction. Recovery, distance and moment
   metrics can disagree. Conditioning on N does not equalize field costs and
   does not resample units within portfolios.
3. **S1, strict PB+GPD 2025.** Establish exact sample-prefix matches and
   require all 10 PB and 4 GPD unit labels and positive individual identified
   mass records for both methods. Exclude invalid unit/count and duplicate
   collection-ID sites; report differing measurement coverage. Rarefy equal
   numbers of *already weighed* animals, a distinct diagnostic from equal
   total captured N. For the joint capture/weighing simulation, match the
   same nested PB subsets at each budget and compare PB-only with PB plus
   the entire GPD (four arms together, not four independent protocols).
   Reference = observed measured union; no assertion of unbiased
   representativeness for unmeasured captures. Different methods add effort
   and may have selective weighing, so treat this small support as exploratory.
   No individual mass comparison for DVAC/TM, spiders, isopods, diplopods;
   no linking of earthworm qualitative and quantitative stations.

Fidelity conventions from the consolidation remain exploratory: W1/IQR <=
0.1, absolute skewness and Pearson kurtosis errors <=0.25/0.5. SKR fits are
paired on common informative sites (>=10 pairs, >=3 distinct squared
skewness values, site moments require >=10 actual matched/measured individuals
and >=3 trait levels); quartiles reflect random draws, not population CIs.
No protocol has a cost-based optimum or abundance correction.

Output tables: 01 count/mass support; 02 captured-count bands and 03
whole-unit effort; 04–06 registry audits and scales; 07 equal-captured-N S3,
08 paired SKR; 09 method mass audits; 10 equal-weighed-N S1, 11 SKR;
12–13 joint protocol/count/measurement curves; 14 paired incremental
contrasts at identical Barber subsets; 15 matched SKR. All are aggregates.
Missing or small-support values must be reported, not extrapolated.

### Objective-specific convergence and resource decisions (S1–S4)

Targeted extension of the frozen consolidated and capture tradeoff runs.
From `L3_SamplingDesign`:

```bash
Rscript --vanilla tests/objective_convergence_smoke.R
OC_DRAWS=500 Rscript --vanilla R/objective_convergence.R /private/source_root /private/all_clean_sp.csv /private/objectives
Rscript --vanilla R/autonomous_decision.R /private/consolidated /private/capture_tradeoff /private/objectives
OC_DRAWS=500 Rscript --vanilla R/autonomous_tail.R /private/source_root /private/all_clean_sp.csv /private/objectives
Rscript --vanilla R/autonomous_figures.R /private/objectives
```

The first run computes exact nonempty subsets of the strict nominal effort,
separately by frame. In S1, masses are limited to already measured animals;
identified count-based Hill metrics use the same sites. In S3, trait
distributions use only matched counts and the external species-level trait.
References are the observed maximum in each frame, never the true community.
W1 and W2 on log-traits are normalized by the frame's individual IQR (S1)
or species-unweighted IQR (S3); count-weighted IQR is an S3 sensitivity scale.
KS is unscaled. A one-value reference is not informative for distribution
distances; high moments require the declared minimum support. Report both
conditional and all-site success, plus denominators, not only successes.
The exact subset probabilities are averaged with equal site weight; 500
nested permutations evaluate common-site rank correlation and dispersion, and
spatial-block bootstrap gives descriptive uncertainty (not a survey CI).
Equal numerical distance thresholds do not represent equal ecological errors.
Rank stability is not validation of an environmental gradient.

The method comparison draws the same realized captured N (20, 50, 100)
from paired portfolios, including unmatched individuals. Compare gain and
loss of distinct external trait values, their net difference, and W1
success against the observed union. Equal-method weighting is a sensitivity
estimand, not a density correction. PB+GPD and full four-method frames are
separate. No merging of quantitative and qualitative earthworm sites.

The decision script reuses the 200-draw frozen aggregates after confirming
identical input MD5 manifests. It reports exact resource nondominance and a
two-percentage-point rounding sensitivity (not statistical equivalence);
resources are units, requested weighing budget and explicit GPD addition.
The 60/80/90% target grid includes 95% feasibility; W1 and moment criteria
are marginal rather than simultaneous success probabilities. Costs and
cost-optimal field allocations cannot be inferred. S4 LOSO vs S2 is compared
on the same held-out support per calibration threshold; coverage is reported
alongside fidelity. Do not select thresholds merely by lowest error on
changing test support.

The new post-identification priority is an allocation strategy, not an S5:
species with training-only extreme mean log mass receive higher priority;
the focal spatial block is excluded. Require at least 5 masses in 2 other
blocks, else neutral priority. Within-species selection remains random;
reconstruct with N_s/n_s weights. Compare paired changes against
proportional stratification; no oracle access to focal unmeasured masses.
Test at maximum effort as a targeted sensitivity, not a new joint grid.

Private outputs 01–04: exact convergence, rankings, scale audit,
complementarity gains/losses; 05–07: Pareto and resource targets; 08: LOSO
coverage/sensitivity; 09–11: weighing allocation contrasts and tail priority.
Include input hash and settings manifests. Figures F01–F07 refer to these
tables. Exact-frame aggregates are written as checkpoints. Keep all private
outputs outside Git. The synthetic objective test and actual restricted-input
runs are required before use.

### Harmonized environmental context and inference sensitivity

Use a frozen, shared environmental table for RMQS and #Vers2022; this adds
covariates, not another trait scenario. With GDAL CLI, curl, terra, data.table
and the existing QuantEco-R environment:

```bash
Rscript --vanilla tests/environment_covariates_smoke.R
bash R/fetch_environment_rasters.sh /private/environment/rasters
Rscript --vanilla R/environment_covariates.R /private/source_root /private/all_clean_sp.csv /private/environment/rasters /private/environment/extract
Rscript --vanilla tests/environment_inference_smoke.R
EI_DRAWS=200 Rscript --vanilla R/environment_inference.R /private/source_root /private/all_clean_sp.csv /private/environment/extract /private/environment/inference
Rscript --vanilla R/environment_figures.R /private/environment/inference
Rscript --vanilla tests/functional_profile_smoke.R
Rscript --vanilla R/functional_profile.R /private/source_root /private/all_clean_sp.csv /private/environment/extract /private/environment/functional
```

Data sources: CHELSA v2.1 baseline 1981–2010
(<https://www.chelsa-climate.org/datasets/chelsa_bioclim>), BIO1, 4, 12,
15, 17 (~1 km); SoilGrids WCS mean maps
(<https://docs.isric.org/globaldata/soilgrids/wcs.html>) at native 250 m,
pH in water, SOC and clay, 0–5, 5–15, 15–30 cm. Download fixed public
France envelopes; no station coordinate is sent to a remote point API.
Extract containing cell without interpolation. CHELSA TIFF scale and offset
are applied by terra; BIO4 additionally divided by 100 to yield SD in °C.
SoilGrids encodings converted per
<https://docs.isric.org/globaldata/soilgrids/SoilGrids_faqs_01.html>:
pH/10, SOC dg/kg /10 (g/kg), clay g/kg /10 (percent).
Require valid same-depth pH for soil cells without reliable nodata metadata.
Missing signals remain missing. SoilGrids values are predictions not site
measurements, and WCS latest is not a permanent version: retain raster hashes
and freeze the extracted values for future runs. No uncertainty intervals
downloaded at this exploratory stage.

Validate coordinate orientation against the declared France envelope.
The source RMQS coordinate headers can be reversed; only a consistent
orientation is admitted. Mixed orientations stop the run and conflicting
coordinate pairs within a name-year are excluded; no averaging or imputation.
Bridge register station codes only via exact explicit normalized sample
prefix, year and station number, requiring a unique match. Do not equate
unverified CD_STATION and register identifiers. Keep station-year and
spatial block distinction. Use #Vers2022 quantitative protocol declarations
only, no qualitative or historical linking. Manifest contains input and raster
MD5, native resolutions and source URLs. The private extract contains
station keys and covariates, without coordinates. Do not commit it.

Initial inference sensitivity: reuse strict complete observation-unit
frames and existing S1/S3 supports. 200 targeted nested permutations,
fixed standardized slopes on common informative sites, nine declared
univariate predictors (altitude, five CHELSA variables, three 5–15 cm
SoilGrids variables). Minimum 20 reference/pair sites and five distinct
predictor values; compare sampled vs paired reference and vs complete
reference. Operational success requires absolute standardized slope error
<=0.1 and at least 80% of informative reference sites. Sign agreement
reported only for |reference beta|>=0.2. These thresholds are illustrative:
correlated covariates, weak slopes, selection of site support, and spatial
dependence preclude causal or independent-effect interpretation. No
significance selection or environmental extrapolation. Depths 0–5 and
15–30 remain available for sensitivity. Max observed effort is a reference,
not ground truth.

For SKR, fit Pearson K on S^2 for log and raw trait values, at least ten
paired informative stations and three distinct S^2 values. Higher moments
require >=10 individual measurements/counts and >=3 distinct trait values.
Track full and paired slopes, intercepts and residual RMSE, with 0.1 / 0.25 /
0.5 absolute tolerances and >=80% support (0.5x and 2x sensitivity).
Joint success is a draw-level event for those criteria, not a combination
of marginal local success frequencies. The 100% reference is an identity,
not validation. Existing capture x weighing analyses are retained, not
re-run; this extension specifically targets capture-stage inference.

Trait size-class profiles use exact hypergeometric probability under
rarefaction of the observed captured pool, with equal N=20/50/100 and
unmatched counted animals in the denominator. Size bins based on unweighted
species-level BETSI quartiles within each strict protocol frame. Report
paired exposure/coverage contrasts and descriptive site bootstrap intervals;
do not interpret these as occupancy detection probabilities or density.
For comparison of carabid mass and length, use on-site measured individuals
with both BETSI length and held-out spatial-block species mean mass available.
S2 training minimum five masses at two other blocks, no focal records.
Compare ranks and separate standardized environmental slopes on common
finite station support; no raw unit equivalence or inference of individual
length. No new S5.
