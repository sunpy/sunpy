# Map performance after the NDCube migration

This investigation follows [SunPy #8945](https://github.com/sunpy/sunpy/issues/8945).
The original benchmarks time FITS map creation and AIA resampling. The added
cases time those same operations through the first `.wcs` lookup, separate map
construction from FITS reading, and measure WCS lookups on a map prepared outside
the timed operation.

## Method

The comparison uses pre-migration revision `2c532f50` and migrated revision
`8881351b`. Both ran with the same ASV benchmark definitions and Python
environment on Linux, on logical CPU 2 of an Intel Core i7-13650HX, with
OpenBLAS, MKL, and OpenMP limited to one thread each. The environment used
Python 3.12.13, NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3, NDCube 2.4.3,
ASV 0.6.6, and ASV Runner 0.3.2. Both revisions used the same
`AIA_171_IMAGE` and `HMI_LOS_IMAGE` FITS samples.

`WCSAccess` times one lookup per sample. ASV constructs a fresh map outside the
timer for each sample. The `first` case performs the first caller lookup after
construction. The `cached` case reads the property once during setup. The
`after_edit` case warms the cache, then changes `CRPIX1` during setup to force
a rebuild in both revisions.

From the benchmark branch, with ASV and the SunPy map dependencies in an
activated environment:

```bash
before_checkout="$(mktemp -d)"
git worktree add --detach "$before_checkout" 2c532f50
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
map_benchmarks='map\.(Creation|CreationFromArray|Resample|WCSAccess)\.time_'

asv machine --yes
ASV_PYTHONPATH="$before_checkout" asv run -E existing --record-samples \
  --cpu-affinity 2 --set-commit-hash 2c532f50 -b "$map_benchmarks"
ASV_PYTHONPATH="$PWD" asv run -E existing --record-samples \
  --cpu-affinity 2 --set-commit-hash 8881351b -b "$map_benchmarks"
asv compare 2c532f50 8881351b
```

## Results

Values are ASV medians. Each ± value is half the interquartile range across
timing samples on this machine. ASV recorded 40 samples for each WCS access
case on each revision.

| Operation | Instrument | Before | Migrated |
| --- | --- | ---: | ---: |
| Create map from FITS | AIA | 23.6 ± 0.2 ms | 30.4 ± 0.3 ms |
| Create map from FITS | HMI | 2.50 ± 0.07 ms | 10.3 ± 0.3 ms |
| Create map from FITS and access WCS | AIA | 31.4 ± 0.3 ms | 31.2 ± 0.6 ms |
| Create map from FITS and access WCS | HMI | 10.9 ± 0.4 ms | 10.3 ± 0.3 ms |
| Create map from preloaded data and metadata | AIA | 407 ± 10 µs | 4.07 ± 0.10 ms |
| Create map from preloaded data and metadata | HMI | 390 ± 6 µs | 7.53 ± 0.10 ms |
| Create map from preloaded data and metadata and access WCS | AIA | 5.26 ± 0.10 ms | 4.26 ± 0.20 ms |
| Create map from preloaded data and metadata and access WCS | HMI | 9.30 ± 0.30 ms | 7.59 ± 0.07 ms |
| Resample to 100 × 100 | AIA | 1.18 ± 0.03 ms | 5.40 ± 0.09 ms |
| Resample to 100 × 100 and access WCS | AIA | 6.05 ± 0.10 ms | 5.74 ± 0.50 ms |
| First WCS lookup after map construction | AIA | 4.84 ± 0.10 ms | 69.0 ± 2.0 µs |
| First WCS lookup after map construction | HMI | 8.07 ± 0.20 ms | 44.8 ± 4.0 µs |
| Cached WCS lookup | AIA | 74.0 ± 6.0 µs | 56.4 ± 0.9 µs |
| Cached WCS lookup | HMI | 46.1 ± 4.0 µs | 32.6 ± 0.6 µs |
| WCS lookup after editing `CRPIX1` | AIA | 4.50 ± 0.09 ms | 3.56 ± 0.09 ms |
| WCS lookup after editing `CRPIX1` | HMI | 7.99 ± 0.10 ms | 6.97 ± 0.10 ms |

The original benchmarks detect a 4.56× slowdown for AIA resampling and a
4.12× slowdown for HMI map loading. An earlier ASV run on the same revisions
measured 4.42× and 3.93×, respectively. The combined benchmarks show similar
totals for workflows that also need the WCS. The first-lookup and post-edit
benchmarks show where the work moved and how much it costs to rebuild on
each revision.

## Bottleneck

On the migrated revision, the NDCube constructor accesses `self.wcs` to
validate that a WCS is present. AIA resampling calls the same constructor to
build its output map. This moves WCS construction ahead of the caller's first
lookup. A separate interpolation-only timing took 0.71 ms before the migration
and 0.72 ms after it.

The table below gives cumulative times from `cProfile` for 75 invocations on the
migrated revision. The rows overlap because observer calculation is part of WCS
construction. The profile includes instrumentation overhead.

| Profile | Total | WCS construction | Observer coordinate within WCS |
| --- | ---: | ---: | ---: |
| AIA resample to 100 × 100 | 0.714 s | 0.537 s | 0.324 s |
| HMI map creation from FITS | 1.637 s | 1.059 s | 0.838 s |

For HMI, the observer calculation included 0.630 s in the transform from
heliographic Carrington to heliographic Stonyhurst coordinates. For AIA
resampling, the new-map constructor accounted for 0.605 s overall. The benchmark
changes leave runtime behavior as it was. Deferring WCS construction would
require addressing NDCube's initialization check and SunPy's eager validation
and warning behavior.

## Validation

`asv check -E existing` passed. The full 24-benchmark suite completed on the
migrated revision with `asv run -E existing --quick --dry-run --cpu-affinity 9`.
The quick run exercised benchmark setup and execution. The repeated,
CPU-pinned runs in the results table provide the timing measurements.

Instrumentation confirmed that the timed `first` lookup builds a WCS once on
the pre-migration revision and zero times on the migrated revision for both
instruments. The `cached` lookup builds zero on both revisions. The
`after_edit` lookup builds one on each revision and returns a WCS with the
updated reference pixel.

The focused map test run reported 421 passed, 1 skipped, and 7 deselected.

```bash
python -m pytest -q sunpy/map/tests/test_mapbase.py \
  sunpy/map/sources/tests/test_aia_source.py \
  sunpy/map/sources/tests/test_hmi_source.py
```

The AIA resampled images were pixel-identical across revisions. Across 25
sampled output coordinates, the maximum absolute difference in either
helioprojective axis was approximately `4.14e-11` arcsec.
