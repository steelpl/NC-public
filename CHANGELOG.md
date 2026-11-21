# Changelog

## [1.1.0] - 2026-11-21

### Changed

- For three products, NC uses the closed-form one-factor solution when the covariance signs and bounds admit it. Otherwise it compares bounded candidates. Degenerate inputs also receive numerical starts.
- NC fits standardized covariances. For positive changes in product units, standardized loadings and fit scores are invariant, while error covariances transform to the corresponding native units.
- For larger systems, NC uses multiple starts with bounded weighted-median updates and checks positive semidefinite feasibility before selecting a candidate. The numerical solution has no global optimality guarantee.

### Notes

- Outputs can differ from the previous implementation (1.0), particularly for three products. Under the classical triple collocation assumptions, the admissible three-product solution gives the triple collocation error variances.
