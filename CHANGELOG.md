# Changelog

## 2026-12-25 | Two-product NC beta (unpublished)

- Integrated pooled-lag IVd in NC.m and removed the annual amplitude estimator and its example and tests. Dated pairs no longer revert to equal gain when the data are insufficient.
- Use NC(X,dates) or NC(X,dates,opts) instead of NC_pooled. Supply lagCov and links in opts to NC(Q,opts) instead of calling NC_pooled_moments. The standalone files have been retired.
- Preserved supplied-gain and covariance-only fits and the published solver for three or more products.

## 2026-12-13 | NC v2 two-product beta (unpublished)

- Added a constraint on the relative signal response for two products. `NC(Xtrain, dates)` estimates the ratio from annual amplitudes on common training days. The fit requires no reference observations or third product.
- **Change for N = 2.** With only `NC(Q)`, the solver now assumes equal responses and issues a warning. Two-product results can differ from v1.1.0. Pass a positive `pairGainRatio` to set the constraint or use `pairFallback = 'error'` to reject an unsupported automatic fit.
- Added a synthetic example, SNR estimation and merging helpers, and numerical regression tests. Two-product fits report `info.pair.status = 'beta'` and `info.pair.publicationStatus = 'unpublished'`.
- The covariance solver for N ≥ 3 is unchanged. The published article and archived figures refer to the original method.

## 2026-12-08 (repository tooling; NC solver unchanged)

### Added

- `Example_NC.m`: quick-start example opened by the MATLAB Online button in the README.
- `boxplot_base.m`: base-MATLAB box plot used by `Sim_WA_Comparison.m` when the Statistics and Machine Learning Toolbox is not available. No toolbox is now required.

## [1.1.0] - 2026-11-21

### Changed

- For three products, NC uses the closed-form one-factor solution when the covariance signs and bounds admit it. Otherwise it compares bounded candidates. Degenerate inputs also receive numerical starts.
- NC fits standardized covariances. For positive changes in product units, standardized loadings and fit scores are invariant, while error covariances transform to the corresponding native units.
- For larger systems, NC uses multiple starts with bounded weighted-median updates and checks positive semidefinite feasibility before selecting a candidate. The numerical solution has no global optimality guarantee.

### Notes

- Outputs can differ from the previous implementation (1.0), particularly for three products. Under the classical triple collocation assumptions, the admissible three-product solution gives the triple collocation error variances.
