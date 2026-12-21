# L3 Sampling Design — development conventions

- Work from the current Git branch and check upstream before modifying code.
- Keep the scientific meaning of scenarios explicit: S1 individual mass;
  S2 observed arithmetic species-mean mass; S3 external BETSI species trait
  (length for carabids, fresh weight for earthworms in the pilot). Do not
  compare raw length and mass units or silently impute missing traits.
- Document changes in methods, support/denominators, assumptions, and limitations.
  Distinguish effort to capture from effort to measure traits. Do not treat
  observed maximum effort as ecological ground truth.
- Keep raw datasets, BETSI dumps, station or individual records, unpublished
  outputs and secrets outside Git. Only publish code, methodological
  documentation and synthetic tests unless the project owner approves
  release of particular data or results.
- Run the synthetic test before committing changes; rerun the analysis on the
  restricted input when available. Describe tests performed and limitations.
- Develop via feature branches. Do not merge to main or publish results
  without the project owner's approval.
