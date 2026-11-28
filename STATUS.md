# Status

Working notes on what is in progress and what comes next. Updated as work moves; the plan of
record for the current item is in the section below.

## Released

- 0.1.0 (2026-11-28): 29 methods of 13 tools and the generic rules, 76 release-specific
  behaviours, each checked against its original tool; plots and the report; the site with the
  review and the guides. Branch `release/0.1.0`, tag `0.1.0`. See the changelog.

## In progress: 0.2

The methods of the *Planned* pages for RNA, one pull request each, in the order their originals
can be checked: each moves its page to its tool and the full template, implements it, and adds an
oracle. Decided (November 2026), from the research notes' summary (`docs/_research/planned-rna.md`):

1. [x] DropletQC (`v0.2-dropletqc`): `dropletqc`, `identify_empty_drops` of v1.0.0, and the ks
   estimators it runs on (`primitives/ks.py`). Its call depends on the installed ks: 1.14.3
   changed the binned estimator (`--ks-version`). The nuclear fraction comes from `obs`, a table,
   or the unspliced fraction as an approximation; the BAM reader and `identify_damaged_cells`
   (mclust's EEI mixture) are follow-ups. Validated against DropletQC with ks 1.14.2 and 1.15.3:
   identical calls on 7 cases (PBMC 1k and simulated).
2. [ ] miQC: flexmix's mixture of regressions, seeded.
3. [ ] DIEM: its EM, with R's k-means (Hartigan-Wong) and irlba; a staged oracle.
4. [ ] CB2: the knee, hclust, R's `rmultinom`, emptyDrops; the cluster test within its noise band.
5. [ ] alevin's naive Bayes whitelist: a harness from `WhiteList.cpp`, on alevin's own features.
6. [ ] dropEst's classifier, valiDrops, DropSift, SiftCell: staged oracles, after the above.

## In progress: Explained, a learning section

Beside the reference pages, a section that teaches each family of methods: a page that builds
the family's idea, then a page per tool that applies it, with figures from the methods' own code
on PBMC 1k and the spinal cord nuclei, and a few interactive figures. Decided (November 2026):
named *Explained*; pitched at methods developers (derivations welcome, warm-ups short); figures
drawn by `docs/_scripts/explained.py` plus small widgets in plain JavaScript; every identity a
page derives tested against the code (`tests/test_explained.py`); one family first, as a pilot.

1. [x] The section's index, From droplets to the rank curve (first called The barcode-rank
   curve), and the knee-geometry family with its nine
   tools (branch `explained-knee`). Findings the pages teach from: a chord on the cumulative curve
   keeps the barcodes above the window's mean (dropbead, UMI-tools, alevin-fry, zUMIs); the refit
   loops are maps whose fixed points are the answer, and alevin-fry's ×5 sits past a saddle-node
   bifurcation that UMI-tools' ×3 does not reach; Kneedle's searched sensitivity picks the first
   maximum whose fall beats S / (n − 1); alevin's tangent is a count above ln(sum) × the mean
   below; dropEst's lag scales with the barcodes it is given.
2. [x] From droplets to the rank curve, revised after review: it now starts from the experiment (five
   drawn steps; why most droplets hold no cell, by Poisson loading; why an empty droplet is not
   empty; stray barcodes, which outnumber the droplets and are not sequencing errors), draws the
   three kinds of barcode, explains the cliff by turning the curve on its side (a sum of each
   kind's survival count, standing still in the gap), shows where cell types sit (rough marker
   labels: neurons top the nuclei and glia make the bend; a count cut is a cell-type filter), and
   gives each of the four drawings its own section. A second review renamed it From droplets to
   the rank curve and added: the load worked through as a calculation (10x's multiplet table fits
   about 100,000 droplets) with droplet grids at three loads; drawings of the soup and of the
   three suspected sources of stray barcodes; the first knee plot as the simulation beside PBMC
   1k; and one widget, at the end, with all four drawings on a simulation (no sideways view, no
   barcodes in between).
3. [x] Knee geometry, revised in the same spirit: it opens with three drawn answers to "what is
   a bend" (the farthest point from a chord, the greatest curvature, the tangent from the
   origin); its first figure draws the knees on the simulation beside PBMC 1k; the chord section
   shows that the chord's ends decide where the tangent lands (correcting "linear knees sit at the
   top of the bend": it depends on the window); the mean rule is worked by hand on ten barcodes;
   the refit loop is drawn on the curve, with a how-to-read cobweb and PBMC's flat map; and the
   power law is derived step by step. The nine tool pages are next.
4. [ ] The other families, in the reading order: rank and threshold, density, mixture, test
   against ambient, classifier.
5. [ ] Once two families are written: check the tool-page template in `test_docs_are_accurate.py`
   as the method pages' is.

## 0.1.0: how it was built

Every knee and threshold heuristic and every statistical test, each checked against its
original tool, with a page per algorithm and the review pages. Decisions (November 2026):

- One name throughout: PyPI `sc-droplets`, import `sc_droplets`, command `sc-droplets`.
- GPL-3.0-or-later. Cell Ranger 2.x (AGPL) and 7.2+ (10x licence) code is never copied: the
  method page is the specification and the implementation is written from it.
- A method spec is `id[@tool_version][:name=value,...]`; each `Variant` covers a half-open range
  of tool releases; `Gap` marks releases that cannot be reproduced (Cell Ranger 6.0–7.1: no
  code, and no rule matches 10x's outputs). Releases without code but whose outputs a rule
  reproduces exactly get a variant (Cell Ranger 4.0, 5.x).
- Heavy models are documented, not implemented: CellBender's VAE, EmptyNN, dropkick.
- Branches (November 2026): `dev` collects merged work in progress, `main` only releases; each
  milestone is a pull request into `dev`, which the agent may merge once checks pass.
- Validation: exact against the original for deterministic methods; for Monte Carlo methods,
  ≥ 99.5 % agreement of called barcodes with every disagreement inside the noise band.
- Visualisation is part of the package: knee, density, per-method diagnostics, compare, QC,
  splicing (unspliced fraction), and an HTML report.

Milestones, each its own pull request after the scaffold:

- [x] 0. Scaffold (straight to `main`): registry, counting, results, readers, `top-n`,
  `threshold`, `pl.knee` and the terminal knee, CLI (`methods`, `inspect`, `call`, `compare`,
  `plot knee`), simulator, docs skeleton with the Overview and the review of earlier
  comparisons, CI.
- [x] 1. Shared primitives + Cell Ranger + STARsolo (PR from `milestone-1-cellranger-starsolo`).
  - Cell Ranger 2.x/3.x ported from 3.0.2 (MIT); 7.2–10.1 written from the clean-room
    specification in `docs/_research/cellranger-7.2-plus-spec.md`.
  - Validated exactly against 10x's filtered matrices for 2.1, 3.0, 7.2 (4 Flex samples with
    the high-occupancy filter), 8.0, 9.0; 10.0 within 15 borderline barcodes (tie order of
    numpy's SIMD sort on 10x's machine).
  - STARsolo exact against STAR 2.7.10a and 2.7.11b (`oracles/starsolo/run.sh`, run by
    `.github/workflows/oracles.yml`).
  - Not done, moved to follow-ups: targeted (gradient) calling; the antigen aggregate rule;
    zero-target-UMI removal; per-sample splitting of a whole multiplexed Flex matrix.
- [x] 2. DropletUtils (PR from `milestone-2-dropletutils`): `dropletutils-barcoderanks` (knee rules
  of 1.0, 1.10, 1.12, 1.28, 1.30), `dropletutils-emptydrops` (ten variants, 1.0 – 1.30),
  `dropletutils-emptydropscellranger` (1.14, 1.18.1), `dropletutils-defaultdrops`.
  - Decisions: the Monte Carlo is reproduced bit for bit (R's `set.seed` stream, dqrng seeds,
    PCG32, Boost's alias table, ziggurat exponential and gamma), not statistically; default seed
    100 (the vignette's). The DM alpha needs R's `lgamma` and x87 long-double sums, emulated where
    numpy has no 80-bit type, so results are those of R on x86-64 on every platform.
  - Oracle: `oracles/dropletutils/run.sh`, one pixi environment per release from bioconda
    (1.0.3 … 1.30.0; 1.28 by evaluating its `barcodeRanks.R` inside 1.30), on pbmc_1k_v3 (6.8 M
    barcodes): knee, inflection, defaultDrops, every emptyDrops / emptyDropsCellRanger p-value,
    alpha, FDR and call identical. R's `smooth.spline`, `lgamma`, `sum` and the Monte Carlo are
    each checked against R in `tests/test_primitives_dropletutils.py`.
  - Not done: 1.0 – 1.2's Dirichlet-multinomial (R's `rgamma` in R's single stream; refused, the
    multinomial runs); `known.empty`.
- [x] 3. UMI-tools, alevin, alevin-fry, Drop-seq (dropbead), bustools, dropEst bounds, zUMIs,
  Kneedle (kneed 0.8.5 / 0.8.6 / 0.9.0, vendored), cellsweep empty step, CellBender priors.
  One pull request into `dev` per tool (or small group), so each review stays small.
  - [x] UMI-tools (`milestone-3-umitools`): `umitools-distance` (1.0.0+), `umitools-density`
    (0.5.0+). Ported from its MIT source; one variant each (the thresholds never changed).
    Oracle: `oracles/umitools/run.sh` calls UMI-tools' own functions in 0.5.5, 1.0.0 and 1.1.6
    (bioconda, each with its numpy and scipy) on the matrix's per-barcode totals of pbmc_1k_v3
    and pbmc4k: identical barcodes in all 32 cases. Not offered: `--ed-above-threshold`
    (needs the barcode sequences).
  - [x] Kneedle (`milestone-3-kneedle`): `kneedle`, four behaviours of kneed (0.5.1, 0.7.0,
    0.8.6, 0.9.0) found by diffing every release; yascp's search for the sensitivity as the
    default. Oracle: `oracles/kneedle/run.sh` runs kneed 0.6.0, 0.8.5, 0.8.6, 0.9.0 (conda-forge)
    on pbmc_1k_v3 and pbmc4k, 5 settings each: identical knees in all 40.
  - [x] cellsweep (`milestone-3-cellsweep`): `cellsweep-empty`, two releases' rules (0.1.0 –
    1.0.1, 1.0.2) plus `mx_filter` and manual cutoffs; 1.0.2 takes the installed kneed's
    behaviour (`--kneed-version`); computed in the matrix's dtype (float32 by default). Oracle:
    `oracles/cellsweep/run.sh` calls cellsweep's own `infer_empty_droplets` (PyPI) on float32
    AnnData of pbmc_1k_v3 and pbmc4k: identical cutoffs in all 40 cases. On raw 10x matrices its
    automatic rules are poor (to 1.0.1 the cut is at rank 1 or 2; `mx_filter` with zeros calls
    every barcode): the review should say so.
  - [x] CellBender (`milestone-3-cellbender`): `cellbender-prior`, what `remove-background`
    decides before training, in three forms (0.1.0; 0.2.x; 0.3.0 – 0.4.0, whose prior code is
    unchanged): the priors, and four classes (probable cells, other analysed droplets,
    surely-empty droplets, excluded). Ties ranked as numpy's classic quicksort. Oracle:
    `oracles/cellbender/run.sh` builds CellBender's own `SingleCellRNACountsDataset` from each
    release's tagged source (torch, pyro, numpy before 1.25) on pbmc_1k_v3 and pbmc4k: identical
    priors and classes in all 52 cases. Not offered: 0.3.0_rc's pyro mixture, `--model simple`,
    `--ignore-features`.
  - [x] alevin-fry and bustools (`milestone-3-bustools-alevinfry`): `alevinfry-permit-list`
    (single-barcode rules unchanged since 0.1.0; unfiltered floor from 0.4.2; Flex input's own
    rules in 0.12–0.17) and `bustools-allowlist` (one rule since 0.39.3; the sample is every
    barcode in the first 100,000 records, not 200). Oracles: programs built from alevin-fry's
    source at 0.1.0, 0.11.2, 0.17.1, 0.19.0 (Rust from conda-forge), 32 cases; bioconda's
    bustools 0.39.3, 0.41.0, 0.43.2, 0.45.1 on BUS files written from the matrix, 16 cases; all
    identical. Findings: alevin-fry's `--expect-cells` keeps 75,014 barcodes on pbmc4k (E =
    5,000); its 0.12–0.17 Flex rule keeps every barcode with a count.
  - [x] alevin (`milestone-3-alevin`): `alevin-initial-whitelist`, six forms across salmon
    0.11.0 – 1.10.3 (0.11's off-by-one knee; expected and forced cells from 0.12; `--keepCBFraction`
    from 0.13; the read floor from 0.14; forced cells F − 1 in 0.14.1 – 1.1.0). Oracle: programs
    built from each tag's `Alevin.cpp` (0.11.3, 0.13.1, 0.14.0, 1.1.0, 1.10.3; conda-forge's gcc),
    34 cases: identical counts and whitelists; cells up to barcodes tied at the knee (alevin's
    order there comes from its hash map). The naive Bayes classifier stays planned (0.2).
  - [x] Drop-seq, dropEst, zUMIs (`milestone-3-r-tools`): `dropseq-dropbead` (dropbead 0.3.1),
    `dropest-bounds` (dropestr 0.6.0 – 0.7.9; classes High / Unknown / Low), `zumis-cell-barcodes`
    (zUMIs 2.5.6b – 2.9.7 with inflection 1.3.5 – 1.3.7; 0.0.1 – 2.5.4 a gap: no detection, then
    an Mclust fit initialised on an unseeded random subset). Oracles: the R functions sourced at
    their commits and tags in R 4.4 from conda-forge, 24 cases, all identical. Findings: on raw
    10x matrices dropestr's bounds land among the empty droplets (125,227 expected on pbmc_1k_v3);
    zUMIs' UIK is conservative (594 cells against Cell Ranger's 1,222).
- [x] Cell Ranger 4.0–7.1 from 10x's outputs (`cellranger-gap-4-7`): 17 public datasets of these
  releases, SHA-256-pinned in `tests/datasets.py` (most dataset pages give `--expect-cells`).
  4.0 and 5.x are 3.x with the simulation on its own stream seeded 0 (5.0: aggregate count rule
  first): `cellranger` `v4`, `v5`, identical on 4 datasets. 6.0–7.1 stay a gap: the LT range of
  9,000 is already in 6.0, 6.1 tests per genome, 7.x estimates cells, but no rule is exact on
  every dataset (differences at the FDR cut; the 6.1 two-genome set further off). Evidence and
  the survey script: `docs/_research/cellranger-4.0-7.1-outputs.md`.
- [x] 4. Generic MAD / Otsu / multi-Otsu / KDE valley / GMM (1-D, 2-D); splicing readers,
  `pl.splicing`, knee tracks, separation scores; `pl.density`, `pl.compare`, `pl.qc`, `report`;
  the comparison-on-public-data page. One pull request per group:
  - [x] Distribution rules (`milestone-4-generic-thresholds`): `mad` (scuttle's `isOutlier`, lower
    tail, on log2), `otsu` and `multiotsu` (scikit-image's, 32-bit floats as 0.20+),
    `kde-valley` (lowest point between the two highest peaks of SciPy's `gaussian_kde` on a
    10,000-point grid), and `pl.density` / `plot density`. Each takes candidates above a floor
    (`--min-counts`: 100, DropletUtils' `lower`; multi-Otsu 1). Oracle: `oracles/generic/run.sh`
    runs scuttle 1.0.4 and 1.22.0 and scikit-image 0.20.0 and 0.26.0 on pbmc_1k_v3 and pbmc4k:
    identical in all 120 cases. scikit-image's arm64 builds fuse a multiply-add in multi-Otsu's
    moments and can break a near-tie the other way (1 in 300 random histograms); the port and the
    committed outputs follow x86-64. `kde-valley` is this package's rule: checked on simulated
    populations and against SciPy, not against a tool.
  - [x] Mixtures (`milestone-4-mixtures`): `gmm` (1-D log totals; posterior or zUMIs' 1 %
    quantile rule) and `gmm-2d` (log UMIs and log genes), scikit-learn's `GaussianMixture`.
    Decision: its defaults (tol 1e-3, k-means start, seed 0) are the default, as Python tools run
    it; `--tol` and `--max-iter` give the converged fit. The two differ: on pbmc4k EM stops after
    4 iterations at 4,413 cells, and converges to another optimum at 3,969; mclust 6.1 reaches
    that optimum on pbmc4k and a worse one on pbmc_1k_v3. `gmm-2d` barely moves (4,475 / 4,451).
    Oracle: scikit-learn 1.5.2 and 1.9.1 give the same parameters and calls (32 cases); the
    converged fit is at least as likely as mclust's.
  - [x] Splicing (`milestone-4-splicing`): `metrics.py` (`unspliced_fraction`, `add_metrics`,
    `mito_fraction`, `separation`), the velocyto loom reader, STARsolo's GeneFull − Gene
    estimate, `--splicing` on `inspect`, `call`, `compare` and the plots; `pl.splicing`, knee
    `color=` and `track=`. Decisions: U / (S + U) without ambiguous counts; barcodes match by name,
    else by sequence (velocyto's `sample:...x`, `-1`); separation against uncalled barcodes with
    at least 10 counts; the scores are indicators, not truth. No public splicing data in the
    validation suite yet: the comparison page's sample (kb nac on pbmc_1k_v3) brings it.
  - [x] Compare, QC, report (`milestone-4-compare-report`): `pl.compare` (rank strips per call,
    cells, Jaccard), `pl.qc` (genes and mito against count; the disputed barcodes' genes per
    count beside the agreed cells and the uncalled ones in the band), `scd.report` (HTML, inline
    SVG with dense scatters rasterised, about 1.5 MB for five calls on pbmc4k; the input's file
    name, not its path). Finding on pbmc4k: the barcodes the calls disagree on look more like
    cells than like the uncalled barcodes around them (genes per count).
  - [x] The comparison (`milestone-4-comparison`): `docs/_scripts/comparison.py` runs every
    method with its defaults on five public samples against 10x's own call, with separation
    scores (mito; unspliced for PBMC 1k from `oracles/splicing/run.sh`, kb --workflow nac with
    kallisto's prebuilt human nac index); `docs/_scripts/figures.py` draws the *Visualising calls*
    guide. Images are linked with `relative_url` (pretty permalinks), checked by the docs test.
    Fixes found by the comparison: the separation floor counts gene expression for every call (on
    Flex, Cell Ranger also counts antibodies and met twice the outsiders); kb nac's ambiguous
    counts and alevin-fry's A block (reads within exons, mostly) count as spliced, as kb's
    `--sum cell` and pyroe's velocity output do (left out, PBMC 1k's cells were 0.63 unspliced
    instead of 0.32). The page's findings: Cell Ranger at 10x's release matches 10x's calls; on
    whole cells 17 of 26 methods are within Jaccard 0.9 of 10x; on the nuclei the knee rules
    stop at 1–6k, the tests at 13.5–20k, and alevin-fry, MAD and multi-Otsu take the 158k empty
    droplets; emptyDrops at its defaults hits its Monte Carlo limit there; the disputed barcodes
    below the knee are mostly mitochondrial RNA, which raises the mito score and lowers the
    unspliced one.
  - Real STARsolo runs from the maintainer (GEO GSE168243: six nuclei samples, STAR 2.7.10a,
    EM multimappers, Gene, GeneFull and Velocyto, gzipped, under `output/`): the readers take
    them as they are, Velocyto gives the unspliced fraction (cells 0.52, others 0.33 on
    GSM5134537), and `starsolo-emptydrops-cr@2.7.10a` matches STAR's own filtered barcodes in all
    12 runs (13,221 cells). Kept in the git-ignored `data/`, so not in CI; more such runs are
    available on request (see Next candidates).
  - Moved: the negative-binomial mixture (Cell Ranger ATAC's EM) goes to 0.3 with Cell Ranger
    ATAC, where 10x's own ATAC calls (`singlecell.csv`) can check it; on RNA there is no original
    to check it against.
- [x] 5. Overview pages in full, *planned* and *docs only* pages, guides; release 0.1.0. One pull
  request per group:
  - [x] The review pages (`milestone-5-overview`): *Same idea, different tools* (four families,
    each member run side by side on PBMC 1k and the spinal cord nuclei by
    `docs/_scripts/families.py`) and *Reads, UMIs, ties and rounding*; the overview's Cell Ranger
    row and versions table brought up to 4.0 and 5.x; `cellranger@9.0`, not the unregistered
    `cellranger-emptydrops@9.0`, in the examples. Findings: within a family, the curve, the
    barcodes that enter, which candidate point is accepted and the expected cells move the call;
    rounding, tie order and random numbers move a few barcodes. alevin-fry's `--expect-cells`
    takes the count at rank 0.99·E: with E = 3,000 on PBMC 1k it keeps 119,362 barcodes.
  - [x] The *planned* and *docs only* pages (`milestone-5-planned`), from the research notes
    (`docs/_research/planned-rna.md`, `planned-atac.md`, `docs-only.md`): a template of their own
    (At a glance, How it works, Versions, Parameters, Status, References), checked by the docs
    test, with the indexes `docs/methods/planned/` and `docs/methods/documented/`. 0.2: CB2,
    DIEM, DropletQC, DropSift, valiDrops, SiftCell, miQC, dropEst's classifier, alevin's naive
    Bayes whitelist. 0.3: Cell Ranger ATAC (its outputs pin 1.0–2.1; 2.2 would be a gap) and
    ARC, EmptyDropsMultiome, BAP, SADE. Documented only: CellBender's model, EmptyNN, dropkick,
    BD Rhapsody, ScaleBio, CeleScope (STARsolo's EmptyDrops_CR at FDR 0.001 since 2.0, which the
    package runs), Ambimux, AmbientMapper. Found in the sources: CB2's cluster test is not
    reproducible (unseeded workers); SiftCell needs xgboost < 1.6; ScaleBio 2.1's
    Benjamini-Hochberg may pad with too many zeros (a reading of the source).
  - [x] The guides (`milestone-5-guides`): choosing a method, reproducing a pipeline's calls,
    comparing methods on a sample, read-based methods, multiplexed and Flex runs, beside
    *Visualising calls*. Their commands were run on a simulated matrix; that found a test's
    diagnostics (and so the report) failing when no barcode was tested (Cell Ranger on fewer
    barcodes than its ambient range), now fixed.
  - [x] Release 0.1.0 (`release/0.1.0`): version, changelog, README and home page; the image
    step maps the organisation's quay.io robot (`QUAY_PASSWORD`), which the repository has in
    place of `QUAY_TOKEN`.

Publishing set-up (November 2026): GitHub Pages builds from `main`, `/docs`; the organisation
shares `QUAY_USERNAME` and `QUAY_PASSWORD` with the repository. Not checkable from here, and the
maintainer's to set up if a release's publish run fails there: a PyPI (pending) trusted publisher
for `sc-droplets` (workflow `publish.yml`, environment `pypi`), and the robot's write access to
`quay.io/cellgeni/sc-droplets`. A failed publish job can be re-run once they are in place.

## Follow-ups noticed

- Research notes: `docs/_research/cellranger-starsolo.md` set out Cell Ranger 2.x, 7.2+ and
  Cell Ranger ATAC steps as code-shaped blocks; they are now words and formulas, with the
  provenance of the remaining blocks (3.0.2 and STAR, MIT) stated. The earlier text is still in
  git history on `main` and `dev`; rewriting that history is the maintainer's decision.
- DropletUtils 1.2's default (Dirichlet-multinomial with R's `rgamma`): needs R's `rgamma`,
  `exp_rand` and `norm_rand` (inversion, `qnorm`) ported and drawn one value at a time from the
  single R stream; about 3·10^8 draws per run, too slow in pure Python without a compiled helper.
- Cell Ranger 10.0's ambient tie order: 10x's run sorts with numpy's SIMD argsort. Check whether
  numpy on an AVX-512 runner reproduces it (`np.argsort` default there), and if so offer it as a
  tie-order option.
- Cell Ranger targeted (gradient) calling (7.2–9.0 for hybrid-capture panels; hidden mode in
  10.1): the specification is in `docs/_research/cellranger-7.2-plus-spec.md` §11; no public
  dataset from those releases runs it, so it waits for one.
- Splitting a whole multiplexed Flex raw matrix into samples (probe barcode → sample map) and
  running the high-occupancy filter from the CLI.
- Cell Ranger 1.x: pbmc3k (1.1.0) and pbmc4k (1.2.0, 1.3.0) have raw and filtered MEX files; they
  could show whether 1.x bootstrapped OrdMag, turning the 1.x gap into a variant.
- emptyDrops: a note when `limited` barcodes miss the FDR cut, as DropletUtils' documentation
  advises raising `niters` (on the spinal cord nuclei, 12,988 barcodes beat every simulation and
  none is called).
- DropletQC in the comparison on public data: it needs a nuclear fraction, which only PBMC 1k has
  (kb's); add it there, or with the maintainer's STARsolo Velocyto runs.
- A STARsolo run of pbmc_1k_v3 with Velocyto (the maintainer can make one) would set velocyto's
  unspliced fraction beside kb's on the same reads, and STARsolo's call beside Cell Ranger 3.0's.
- Cell Ranger 6.0–7.1: the 4.0/5.x rule (plus LT's range) reproduces 6 of 8 6.x datasets exactly
  and misses 1–3 barcodes at the FDR cut on two (brain tumour 6.0, PBMC Controller 6.1); 7.2's
  rule misses 4–7 on three of four 7.x datasets. Ideas not yet tried: a different numpy/scipy in
  the SGT fit or `multinomial.logpmf` (last-bit changes only matter at ties), a different BH or
  p-value tie rule, 6.1's per-genome candidate rule. A variant for 6.0–6.1 with a
  boundary-tolerant test (as 10.0) is possible if exactness is given up.
- Cell Ranger 11.0 is out (the 7.2+ release notes list it); `LATEST` is 10.1.0.

- anndata 0.13 lists `X` as the layer `None` in `adata.layers.keys()`; filter it wherever layer
  names are listed.

## Next candidates (after 0.1.0)

- 0.2: CB2, DIEM, DropletQC (with a BAM reader for the intron tag), DropSift, dropEst classifier,
  alevin naive-Bayes whitelist, valiDrops, SiftCell, miQC-style mixture regression.
- 0.3: ATAC and multiome: Cell Ranger ATAC (NB mixture, source 1.2), Cell Ranger ARC,
  EmptyDropsMultiome, BAP, SADE.
