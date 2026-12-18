# Supplementary table index

Reference signature construction reverses model rankings in a LINCS perturbation prediction benchmark

The 21 thematic groups below organize the 53 machine-readable CSV files. For each group one first-look table is identified to reduce reading burden; the companion files give the full analyses, and each numbered table retains its original identifier and full precision. The per-record files, complete intervals, detail files, table notes and scripts are part of the reproducibility record. See Data_guide.md for columns and record counts.

| Topic | First-look table | Companion data/analyses | Evidence |
| --- | --- | --- | --- |
| Seven-model core scores | S33 | S31 | Fixed predictions, matched records, drug-weighted model means and ranks. |
| Pairwise rank reversals | S34 | S39 | All 21 contrasts and supported direction classes. |
| Core sample and fold sensitivity | S36b | S35, S36 | Omissions, matched signatures, NPC and S26 exclusions. |
| Dose and time sensitivity | S55 | S54 | Strict restriction and matched-signature reconstruction. |
| Breadth across cell lines and model pairs | S56b | S56a | Within-cell reversals and changes in pairwise score gaps. |
| Matched benchmark-target comparison | S57b | S57, S57c | Same 3,603 records on three endpoints, canonical-target sensitivity and provenance. |
| Benchmark target and proximity checks | S50 | S47 | Full-fold comparison and target-proximity strata. |
| Reference signature membership | S23 | — | Signature-identifier audit and NPC reconstruction. |
| Benchmark literature audit | S27 | — | Targeted survey supporting the gap in the literature. |
| G2CP adaptation and crossover | S32 | S30, S38 | Adaptation holdout assignment, paired contrast and crossover classes. |
| G2CP metric and weighting sensitivity | S1 | S2 | Alternative scoring and leave-one-cell-line-out checks. |
| G2CP gene centering | S21 | S20 | Drug-level scores and crossed-bootstrap interactions. |
| Reference agreement and geometry | S41b | S40, S41, S42 | Record-level alignment, quartiles and pairwise crossover rates. |
| One-step reference reconstruction | S43 | — | Construction arms and exact matched signature IDs. |
| G2CP MODZ–CD mixtures | S44b | S44 | Mixture construction and crossover estimates. |
| Release versus method | S45 | S45b, S46, S46b | Release and construction comparison; matched-agreement sensitivity. |
| Seven-model reconstruction and mixtures | S48c | S48, S48b, S49, S49b | Ranks, simultaneous families and crossover weights. |
| Shared response and component exchange | S51f | S51, S51b, S51c, S51d, S51e | Shared-response scores, centering, exchange gains and intervals. |
| Drug retrieval and ranking | S52b | S52, S52c | Drug hit rates, selection by correlation and dose/time sensitivity. |
| sci-Plex3 comparison groups | S53 | S53b | Independent screen, construction and exclusion of all target-compound doses. |
| CD matrix integrity and repaired-matrix sensitivity | S58 | — | Byte-level repair of the two evaluation-relevant unreadable CD blocks (the middle block was not modified), checksum verification and repaired-matrix reanalysis of S43, S44b and S48/S48b/S48c; integrity manifest, repair log and full model/pairwise tables are in detail/. |

The companion files for S23, S36, S43, S45, S57 and S58 are in detail/. Figure-data files are in figure_data/.
