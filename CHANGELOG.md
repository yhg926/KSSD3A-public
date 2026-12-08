# Changelog

## 3.3.0 (2026-12-08)

- Stable source release for assembly ANI, read-to-reference ANI and read-to-read
  ANI and SNP estimation. The analysis code and defaults are unchanged from
  public commit `fa44423`.
- Group sketch and ANI options by task and document common workflows. Reuse
  per-sample SNP sketches at both supported folds with `sketch --snp-quick`
  and `ani --estimate-snps`.

- Speed up native SNP evidence collection and direct FASTQ comparisons without
  changing the estimator, the output columns, or the saved evidence format.

## 3.3.0-rc.1 (Pre-release)

- Add experimental read-to-read SNP estimation on Linux. Run
  `ani --estimate-snps` directly on FASTQ or save reusable evidence with
  `sketch --snp-evidence`. Both accept folds 0 and 4; fold 4 is the default.
- Report the estimated SNP count and, on the global comparison route, an
  effective comparable length and SNPs per estimated comparable base.
  An unsupported rate or a comparison without shared evidence is `NA`, not zero.
- Native helpers build from source and are installed by `make install`.
  The build additionally requires a C++17 compiler and Boost headers.
  Existing ANI and sketch defaults are unchanged.

## 3.2.0-rc.1 (Pre-release)

- Add opt-in native `ani --unique-ctx` for read-to-reference Naive ANI. Use
  reference-unique counts when matched unique contexts cover at least 5% of
  full reference contexts; otherwise retain full-context ANI. Apply selection
  before ANI filtering and top-N ranking; preserve full-context AF/count gates.
- Add optional `--unique-ctx-report` diagnostics and explicit `NaiveUnique` /
  `NaiveFull` metric labels without changing the detail table schema.
- Bound adaptive counter/ranking blocks, reuse reference fenceposts across
  batches, and memory-map the existing unfiltered inverted index. No new sketch
  format, marker database, model coefficients or Python runtime dependency.
- Test ownership, selection boundaries, ranking, conflicts, threads, batching,
  coverage compatibility and output failures; add manual and tutorial examples.
- Existing ANI defaults, assembly comparisons, matrix/dedup, browser sketching
  and server configuration are unchanged. This release does not enable the
  option in SketchHub automatically.

## 3.1.1-rc.1 (Pre-release)

- Reject missing mandatory CLI arguments with exit status 64 and diagnostics
  on stderr; propagate `place` failure status through command dispatch.
  Empty sequence lists and invalid `set` inputs no longer silently succeed.
- Preserve ANI 1 / distance 0 at the full-overlap, zero-observed-mismatch
  boundary for Best/Recalibrated output. Previously the learned recalibration
  could add a small residual even to identical sketches, including at fold 0.
  Nonzero-mismatch and partial-overlap calibration is unchanged.
- Reject modern sketch directories passed to legacy `dist` with an explicit
  format explanation and directions to `ani`/`matrix`.
- Add `sketch --asone --sample-name NAME`. The default first-input label is
  retained for compatibility; naming does not alter either mate's sketch data.
- Document missing matrix values and the existing `--exception 2` option:
  distance 2 / ANI -1 are unambiguous sentinels. Numeric defaults are unchanged.

The published `v3.1.0` tag and its benchmarking records remain unchanged.

This release candidate is a tested software checkpoint for follow-up review;
it is not a new frozen scientific benchmark baseline.

## 3.1.0 (2026-09-23)

First tagged release of the minimal public native CLI. The version follows
the existing KSSD3A version series; it is not a claim of paper validation.

### Included Capabilities

- Native sketching, ANI search, distance matrices, representative selection,
  set operations, and abundance-aware composite analysis.
- The zero-anchored low-distance `ctx-naive` calibration and the uncalibrated
  `p_dist` micro-object rate. `p_dist` is not an exact SNP counter.
- Raw-read abundance storage with `sketch -A` and CLI coverage estimation
  with `ani --estimate-coverage`.

### CLI And Packaging

- Add readable ANI selectors: `--metric`, `--format`, and `--values`.
  Existing `-s`/`-m` options and distance formulas remain unchanged.
- Reject invalid ANI/alignment-fraction thresholds, including percentage
  inputs such as `--anicut 95`.
- Report release label, source commit/state, and build details through
  `--version` and `doctor`; retain exact public export checksums.
- Consolidate the CLI manual and add a bundled, checked artificial-data
  tutorial plus task-oriented workflow guide.
- Check docs/completion against the executable, preserve required includes
  with overridden `CFLAGS`, and add automated public-export regression checks.
- Harden public export validation and refuse to overwrite a dirty Git checkout.
- Publish source archives, checksums, and build/source provenance from tested
  annotated release tags. Check default and externally supplied compiler flags.

### Scope And Limitations

- Tested release platform: Linux with GCC, OpenMP, GNU Make, and zlib.
  Other platforms are not qualified by this release.
- `place` remains experimental. Legacy `dist` does not accept current-format
  sketch directories; use `ani` or `matrix` for those inputs.
- This distribution excludes the web server, WASM, private deployment
  configuration, research data, and manuscript/experiment records.
- The separate SketchHub saved-hit coverage executable (`--coverage-from`)
  is not part of this release.
- Release checks verify software behavior and packaging, not biological
  accuracy. See Git history and `SOURCE_COMMIT` for source provenance.
