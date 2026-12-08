# Changelog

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
