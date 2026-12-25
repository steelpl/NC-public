# NC-public

[![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=steelpl/NC-public&file=Example_NC.m)

MATLAB code for **N-Tuple Collocation for Reference-Free Uncertainty Estimation from Multi-Source Hydrological Data: Beyond Triple Collocation and Three-Cornered Hat**, by Hung T. Pham and Seokhyeon Kim.

> [!IMPORTANT]
> **Two-product NC (N = 2) is beta and unpublished.** The constrained two-product estimator in NC v2 is under evaluation. The published article covers the original NC method. For two products, choose the [seasonal amplitude method](#two-product-nc) or [pooled lagged autocovariances](#pooled-lag-ivd).

| Number of products | Status | Recommended call | Example |
| --- | --- | --- | --- |
| N ≥ 3 | Published NC method, v1.1.0 solver | `NC(Q)` | [Example_NC.m](Example_NC.m) |
| N = 2 | **NC v2 beta (unpublished)** | `NC(Xtrain, dates)` | [Example_seasonal.m](Example_seasonal.m) |

![What NC does: four products of one signal with no reference, their covariance Q, the NC split of Q into a shared-signal part and an error covariance, and the resulting error SD and weighted-averaging weight of each product](figures/README_hero.png)

*NC needs only the covariance of three or more collocated products. It splits that covariance into a shared-signal part and an error covariance, which gives each product's error level and its weight for merging. Synthetic example drawn by `Draw_README_Hero.m`.*

The repository includes scripts for reproducing the synthetic covariance experiments, TC–NC and TCH–NC comparisons, NC sensitivity tests, downstream weighted-averaging experiments, graphical abstract, and supplementary feasibility diagnostics. All input samples are generated internally. The repository contains the code, MATLAB-generated figure gallery and compact numeric summaries. Full experiment workspaces remain local under results/.

For direct estimation, start with [Using NC.m](#using-ncm). For the paper experiments and figure gallery, see [the full workflow](#run-the-full-experiment-workflow) and [generated figures](#generated-figure-gallery).

The covariance solver for three or more products is unchanged from [v1.1.0](https://github.com/steelpl/NC-public/tree/v1.1.0). To reproduce the published figures and numeric summaries, use the [code revision used to generate them](https://github.com/steelpl/NC-public/tree/be461e390045f09416e398049ae7c8d21db7230d). The [changelog](CHANGELOG.md) records the changes for two products.

## Quick start

### In the browser (MATLAB Online)

1. Click **Open in MATLAB Online** above.
2. Sign in with a MathWorks account. A free account is enough for MATLAB Online (basic).
3. Accept the prompt to clone this repository into your MATLAB Drive. `Example_NC.m` opens in the editor.
4. Press **Run**. The example takes about a second. It prints the NC error estimates and diagnostics, merges the products with `WA.m`, and draws a two-panel figure.

MATLAB Online (basic, no licence) allows 20 hours per month, 15 minutes of continuous computation, a 15-minute idle timeout and 5 GB of MATLAB Drive storage. `Example_NC.m`, direct `NC` calls and the graphical abstract fit well within these limits, and the [reduced-replication software check](#run-the-full-experiment-workflow) took 78 s on a desktop PC. The full production run of the paper experiments does not; run it on a local MATLAB.

### On a local MATLAB

Download or clone the repository, make its folder the current folder, and run:

```matlab
Example_NC
```

## Citation

Pham, H.T. & Kim, S. (2027). N-Tuple Collocation for Reference-Free Uncertainty Estimation from Multi-Source Hydrological Data: Beyond Triple Collocation and Three-Cornered Hat. *Journal of Hydrology*, 682, 136749. https://doi.org/10.1016/j.jhydrol.2026.136749

See [CITATION.cff](CITATION.cff) for the original NC article. If you use the **unpublished two-product beta**, also report the repository commit, the response ratio method and how often the equal-response fallback was used. The article does not report or validate this extension.

## Requirements

- MATLAB R2025b was used for verification. Earlier releases have not been validated.
- The estimators, paired synthetic experiments, numerical checks, feasibility diagnostics, and graphical abstract use base MATLAB. No Optimization Toolbox is required.
- No toolbox is required. The original TC-NC, TCH-NC and sensitivity scripts call `prctile`, which is part of MATLAB since R2022a.
- `Sim_WA_Comparison.m` uses the Statistics and Machine Learning Toolbox function `boxplot` when that toolbox is installed and licensed, and otherwise `boxplot_base.m`, which draws the same boxes with base MATLAB (see [Changes for MATLAB Online](#changes-for-matlab-online-2026-12-08)). `matlab.codetools.requiredFilesAndProducts` still lists the toolbox for this script because the `boxplot` call remains in the toolbox branch.
- No external datasets, personal paths, or network drives are required.

## Using NC.m

`NC.m` estimates an error covariance matrix from the covariance of collocated products, without requiring observations of the true signal. It can be called directly; the experiment runner is optional.

```matlab
[Ehat, thetaHat, rho2Hat, info] = NC(Q);       % default settings
[Ehat, thetaHat, rho2Hat, info] = NC(Q, opts); % optional settings
```

### Input and a runnable example

`Q` is a **finite, real, p-by-p covariance matrix**. It should be symmetric and PSD, with nonnegative diagonal entries. For three or more products, arrange matched observations `X` in rows and products in columns, then calculate `Q = cov(X)`. For [two products](#two-product-nc), keep the dates and pass the training series directly so NC can estimate the annual amplitudes.

Run this self-contained example from the repository root in MATLAB. The normal random samples are used only to construct the example; NC itself uses the covariance matrix.

```matlab
addpath(pwd,'-begin');
rng(123);
n = 2000;
y = randn(n,1);                 % latent signal, known only in this example
a = [0.8; 1.0; 1.2; 1.1];      % product gains
L = [0.6 0   0   0; ...
     0.2 0.7 0   0; ...
     0.1 0.2 0.5 0; ...
     0   0.1 0.2 0.8];
errors = randn(n,4)*L';         % correlated errors; covariance is L*L'
X = y*a' + errors;              % 2000 observations x 4 products
Q = cov(X);

[Ehat, thetaHat, rho2Hat, info] = NC(Q);
errorVariance = diag(Ehat);
errorSD = sqrt(max(errorVariance,0)); % guard against roundoff near zero
disp(table((1:4)',errorSD,rho2Hat, ...
    'VariableNames',{'Product','EstimatedErrorSD','EstimatedSignalR2'}));
fprintf('Residual PSD feasible: %d; decomposition error: %.3g\n', ...
    info.feasiblePSD,info.decompositionRelativeError);
```

The fitted values need not recover the generating covariance `L*L'` exactly: the covariance alone does not uniquely determine the physical signal/error allocation.

For three or more products, first align timestamps and spatial support, apply quality control, and use the same valid observations for all products.

```matlab
validRows = all(isfinite(X),2);
Xcommon = X(validRows,:);
assert(size(Xcommon,1)>1,'At least two common observations are required.');
Q = cov(Xcommon);
[Ehat, thetaHat, rho2Hat, info] = NC(Q);
```

`cov` removes the sample means. Use enough common observations to estimate a representative covariance; the two-observation assertion is only a computational minimum. Pairwise deletion can produce a covariance assembled from different samples and may make it indefinite. NC does not perform time matching, quality control, bias correction, or detrending for you.

### What the outputs mean

- `Ehat` (`p x p`): estimated error covariance. `diag(Ehat)` contains error variances; off-diagonal entries contain estimated error cross-covariances and can be positive or negative. Covariance units follow the input products; error SD has the corresponding product units.
- `thetaHat` (`p x 1`): fitted signal amplitudes, combining each product's gain and the latent signal standard deviation. This is neither a recovered signal time series nor a vector of merging weights. Its overall sign is ambiguous because `thetaHat` and `-thetaHat` give the same rank-one covariance.
- `rho2Hat` (`p x 1`): `thetaHat(i)^2 / Qused(i,i)`, the estimated squared signal correlation under the model. `Qused` is the symmetrized, possibly PSD-repaired input. A zero-variance product gives `NaN`. These values are model-based estimates, not correlations measured against an observed truth.
- `info`: optimization, input-repair and residual-feasibility diagnostics. Inspect these alongside the estimates, as described below.

## Pooled-lag IVd

For two daily products with a persistent common signal, use the separate **unpublished beta** below. The existing seasonal default in `NC(X,dates)` and the published multi-product solver are unchanged.

```matlab
% X is an N-by-2 matrix of observations and dates is a datetime vector.
[E,theta,rho2,p] = NC_pooled(X,dates,[1 2 3 7],30);
if p.valid
    disp(E)                   % NC point in native units
    disp(p.lower), disp(p.upper) % joint endpoints
else
    disp(p.status)            % no fallback estimate
end
```

On complete pairs, estimate each lag covariance using matched calendar days and a sample divisor of n-1. Pool the two series separately with link counts as weights, retaining lags with at least 30 links by default. Negative lag terms are retained. Both pooled values must be positive. Their ratio gives the squared gain of product 2 relative to product 1. The first pooled value bounds the signal variance from below in product 1 units. The upper bound follows from a positive semidefinite error matrix. For precomputed inputs see [NC_pooled_moments.m](NC_pooled_moments.m).

The NC point minimises the absolute residual covariance over this segment. Use one interpolation fraction for all matrix entries. The relative diameter is the Frobenius distance between endpoints divided by the Frobenius norm of the observed covariance. These are conditional bounds, not confidence limits. The gain assumes a common stationary signal, a constant positive response ratio and negligible error autocovariances and signal-error cross terms at the retained lags. A narrow range can be misleading if errors persist. Check alternative lags and report retained counts. Insufficient links, a nonpositive pool or incompatible bounds return NaN estimates. Run `test_NC_pooled` for a self-contained check.

## Two-product NC

**NC v2 beta (unpublished).** Two products alone can have the same covariance under different allocations of signal and error. This extension keeps the [NC objective](#how-nc-works) and the default positive semidefinite (PSD) constraint. It adds one condition for two products only.

```math
\theta_2 = k\theta_1, \qquad k = A_2/A_1.
```

Here `A1` and `A2` are the amplitudes of the annual cycles of the first and second products. NC fits a constant and annual sine and cosine terms on their common training days, accounting for leap years. It uses the ratio to constrain the fit to the full covariance, including the seasonal component. **No reference observations or third product enter the fit.**

### Try the beta

Run the self-contained [example](Example_seasonal.m) from the repository root.

```matlab
[fit, yMerged] = Example_seasonal();
disp(fit.info.pair)
```

For your own data, align the two products, apply quality control and convert them to compatible physical units. Supply only the training period. `Xtrain` has one column per product and one row per date. Use a strictly increasing MATLAB `datetime` vector with at most one row per calendar day. Gaps and `NaN` values are allowed. NC keeps the original dates of jointly valid rows.

```matlab
[Ehat, thetaHat, rho2Hat, info] = NC(Xtrain, dates);
disp(info.pair.method)
disp(info.pair.gainRatio)
disp(info.pair.seasonal.reason)
assert(info.pair.usable, 'Check info.pair.reason before merging.')
```

The default seasonal fit requires all of the following.

- At least 90 common days across at least three calendar years, with at least 20 common days in each represented year.
- Annual fit R² of at least 0.10 for each product and a phase difference of at most 30°.
- Every estimate obtained by leaving out one year falls between 0.80 and 1.25 times the full training estimate.

| Input or outcome | `info.pair.method` | Response ratio |
| --- | --- | --- |
| Seasonal checks pass | `seasonal-amplitude` | Annual amplitude of product 2 divided by that of product 1 |
| Seasonal checks fail | `equal-fallback` | Assumes `k = 1` and warns |
| Only a 2 × 2 covariance is supplied | `equal-covariance-only` | Assumes `k = 1` and warns because dates are unavailable |
| A positive `opts.pairGainRatio` is supplied | `supplied` | Uses the specified ratio and skips the seasonal fit |

To reject either equal-response fallback, call `NC(Xtrain, dates, struct('pairFallback','error'))` or `NC(Q, struct('pairFallback','error'))`. For a supplied ratio, reverse the product order with `1/k`. If the two input units change by factors `c1` and `c2`, use `k*c2/c1`.

**Interpretation.** The seasonal estimate assumes that the relative annual response also describes the shared signal at other time scales. Product-specific seasonal biases and strong error correlations can violate the assumptions. Equal physical units alone do not justify equal responses. Check `info.pair.fallback`, `info.pair.atPSDLimit` and `info.pair.noSignal`. The flag `info.pair.usable` checks for a nonzero fit and numerical feasibility. Physical identification remains uncertain even if these checks pass.

### Merging and verification

[SNRest.m](SNRest.m) and [SNRopt.m](SNRopt.m) implement [SNR-based merging](https://doi.org/10.1109/TGRS.2021.3107028). The example sets the target variance to the first product's variance on common training days. This choice sets the output scale. Apply the fitted coefficients directly to the original products after subtracting their training means. Applying the ratio again would double the correction.

```matlab
rows = all(isfinite(Xtrain),2);
targetVariance = var(Xtrain(rows,1));
[N, a, snr, fit] = SNRest(Xtrain, dates, targetVariance);
assert(fit.info.pair.usable)
u = SNRopt(N, a);
yMerged = (Xtest - fit.info.sample.trainingMean)*u;
```

The output contains anomalies. Evaluation rows with missing inputs remain missing. To run the pair tests and compare the N ≥ 3 solver with the v1.1.0 test fixture, use the following commands from the repository root.

```matlab
addpath('tests')
test_NC_v2('results')
test_seasonal('results')
```

## How NC works

For centered products, the model is

```math
x_i = a_i y + e_i, \qquad \mathrm{Cov}(y,e_i)=0,
```

so their covariance is decomposed as

```math
Q = \sigma_y^2 aa^{\mathsf T} + \Sigma_e
  = \theta\theta^{\mathsf T} + \Sigma_e,
\qquad \theta = \sigma_y a.
```

NC first symmetrizes the input and standardizes each nonconstant product by its own SD. In correlation units, the common loadings `u` are bounded by one. The fitting criterion is

```math
\min_u \sum_{i\ne j} |R_{ij}-u_i u_j|, \qquad |u_i|\leq 1.
```

For two products, the [unpublished beta](#two-product-nc) minimizes the loss along the constrained response direction. For three nonzero pairwise covariances, the solver tests the exact one-factor solution. When signs or bounds preclude it, the solver compares bounded candidates. With a zero pairwise covariance among three products, or with more than three products, it also evaluates numerical starts and bounded weighted-median coordinate updates. The larger-system search carries no global optimality certificate.

By default, NC enforces a positive semidefinite (PSD) residual and converts the selected signal and residual to native units. Positive changes of units preserve the standardized loadings and fit scores when any response ratio is transformed consistently. When the input is repaired for PSD feasibility, the decomposition applies to the repaired covariance.

The objective favors a small absolute off-diagonal error allocation; error cross-covariances are allowed in the residual. Interpreting the result requires a meaningful common latent signal and signal–error orthogonality. The fitted allocation is a regularized estimate: even with three or more products, correlated errors can admit multiple physically different decompositions. Numerical feasibility alone does not establish unique physical error identification or superior accuracy for every dataset.

### Options and diagnostics

For example, add reproducible random starts to the default spectral starts:

```matlab
opts = struct('nStarts',4,'nRandomStarts',2,'randomSeed',42,'verbose',true);
[Ehat, thetaHat, rho2Hat, info] = NC(Q,opts);
```

Frequently used options and their defaults are:

- `nStarts = min(4,p)`: maximum number of spectral starts requested when the numerical search is used. `info.nStarts` counts evaluated starting candidates, including other candidate families.
- `nRandomStarts = 0`, `randomSeed = 1`: optional additional starts when spectral starts are used.
- `maxIters = 2000`: numerical iteration cap.
- `enforcePSD = true`: apply the residual PSD feasibility map. Set to `false` only for a raw diagnostic; the residual matrix can then be indefinite despite its nonnegative diagonal.
- `repairInputPSD = true`: repair negative input eigenvalues. Setting it to `false` rejects materially indefinite input, allowing only deviations within the numerical tolerance.
- `psdTol = 1e-10`: relative feasibility tolerance in normalized covariance units.
- `verbose = false`: print a short fit summary when enabled.

Other step-size and objective-tolerance controls are defined in the parameter block of [NC.m](NC.m). Changing numerical settings can change the selected solution.

Useful diagnostics include:

- `FitClass`, `standardizedObjective`, `relativeResidual`: fit class, dimensionless off-diagonal loss, and loss relative to the total absolute off-diagonal correlation.
- `inputPSDRepaired`, `inputPSDRelativeChange`: whether and how much the input covariance changed.
- `objectiveBeforePSD`, `objective`, `objectiveChangePSD`: off-diagonal L1 loss before and after the residual feasibility map, in the input covariance units.
- `thetaScalePSD`, `thetaRelativeChangePSD`, `psdRepairApplied`: shrinkage and total signal-vector adjustment during that map.
- `feasiblePSD`, `minErrorCovEigenvalue`, `decompositionRelativeError`: residual feasibility and preservation of the decomposition.
- `startInfo`: initial/final objective, iteration count and stopping flag for each start. A `converged` flag records the stopping rule; it is not a global-optimality certificate.
- `p2Underdetermined`, `physicalErrorIdentified`: structural interpretation flags. The latter is always `false`; NC does not certify physical error identification.

### Using the estimated covariance for merging

`WA.m` computes unit-sum error-covariance weights. Its inputs must be on a common unbiased signal scale; unequal product gains do not satisfy that condition automatically. For the toy example above, the gains are known, so first calibrate the products and re-estimate their error covariance on that scale:

```matlab
Xcalibrated = Xcommon ./ a';    % possible here because the toy gains are known
[Ecalibrated,~,~,ncInfo] = NC(cov(Xcalibrated));
[weights,waInfo] = WA(Ecalibrated);
merged = Xcalibrated*weights;
disp(weights);                 % sum is one; individual weights may be negative
```

For real observations, establish an appropriate calibration separately. `WA.m` applies an explicit relative eigenvalue floor (default `1e-8`) before solving for weights; a PSD covariance can still be singular and require this SPD safeguard. Inspect `waInfo.regularized`, `waInfo.relativeChange` and `waInfo.covarianceUsed`. This numerical conditioning is separate from NC's PSD feasibility map.

## Run the full experiment workflow

Open this folder in MATLAB and run the dependency check. A call with no arguments performs this check only:

```matlab
Run_All_Synthetic;
```

A reduced-replication software check explicitly starts calculations and writes a new timestamped folder under `results/`:

```matlab
options = struct('mode','run','nMC',2,'nSensitivity',2,'nLegacy',2, ...
    'runLegacy',true,'makePublicationOutputs',true);
check = Run_All_Synthetic([],options);
```

Reduced-replication outputs are software checks and must not be used as the reported Monte Carlo results. To reproduce the full synthetic design, explicitly request the production run:

```matlab
runInfo = Run_All_Synthetic([],struct('mode','run'));
saved = runInfo.outputRoot;
```

This uses 500 replicates for each original experiment and each of the 36 paired scenarios, plus 100 sensitivity realizations. Runtime depends on the computer; the runner records stage timings and progress. The workflow is sequential and does not require Parallel Computing Toolbox. Set `runLegacy=false` to run only the base-MATLAB paired/sensitivity suite. A new or empty output folder is required; existing runs are not overwritten or resumed.

The options `nMC`, `nSensitivity`, `nLegacy`, `runLegacy`, `makePublicationOutputs`, and `invisibleFigures` are centralized in `Run_All_Synthetic.m`. Changing replication counts or the scientific configuration creates a different experiment.

## Generated figure gallery

[View all MATLAB figures and PDF downloads](figures/README.md). The gallery contains the full current-code production results: 500 main/original-design replicates, 100 sensitivity replicates, and 1,000 supplementary diagnostic pixels. The small CSV tables and run configuration are included; MAT workspaces, logs, editable FIG files and full replicate records remain local.

To calculate and rebuild the gallery:

```matlab
addpath(pwd,'-begin'); % run this from the repository root
runInfo = Run_All_Synthetic([],struct('mode','run'));
cd(runInfo.outputRoot); % record this directory before running the script below
Figure_Supplementary_NC_PSD_Diagnostic; % script may clear workspace variables
Export_Public_Figures(pwd,fullfile(pwd,'public_gallery')); % new output folder
```

`Export_Public_Figures` reads the saved editable figures and summaries. It does not rerun covariance fits. It writes 600-dpi PNG/vector PDF (preserving the original 300-dpi graphical abstract), removes repeated method legends and axes toolbars, and saves source hashes and settings. Supply a new output directory as its second argument when a gallery already exists. These current-code figures can differ from the earlier submitted manuscript figures; the existing submission documents are not overwritten by this run.

![TC–NC comparison](figures/Sim_TC_vs_NC_results.png)

![Independent-test merging](figures/Figure_R2_Heldout_Merging.png)

## Entry points and output figures

The integrated runner executes the following scripts in isolated stage folders and saves their workspaces and figures. They can also be run individually from a separate output working directory with the repository on the MATLAB path.

- `Sim_TC_vs_NC.m`: original covariance-level TC–NC comparison; `Sim_TC_vs_NC_results.png` (design corresponding to original Figure 1; current NC).
- `Sim_TCH_vs_NC.m`: original TCH–NC comparison and scaling test; `Sim_TCH_vs_NC_results.png` (design corresponding to original Figure 2; current NC).
- `Test_NC_Sensitivity.m`: original SNR, product-number, and sample-length tests; `Test_NC_Sensitivity_results.png` (design corresponding to original Figure 3; current NC).
- `Sim_WA_Comparison.m`: original covariance-based weighted-averaging experiment; `Sim_WA_Comparison.png` (design corresponding to original Figure 4; current NC).
- `run_revision_synthetic(nMC,outDir)`: the additional paired stationary/seasonal experiments with independent training/test samples, known-covariance and equal-weight controls, and raw/PSD diagnostics.
- `run_revision_identifiability(nMC,outDir)`: exact p=2/p=3 decomposition examples and six-initialization/five-floor sensitivity tests.
- `Build_Synthetic_Revision_Artifacts(mainDir,sensitivityDir,newOutputDir)`: generates tables and publication figures from completed CSV outputs, without fitting the models again.
- `Export_Public_Figures(runDir,newOutputDir)`: collects the production figures and compact tables into a public gallery without refitting.
- `Draw_JoH_Graphical_Abstract(outputDir)`: generates the graphical abstract in PNG, vector PDF, and editable MATLAB FIG. This entry point requires no simulations.
- `Figure_Supplementary_NC_PSD_Diagnostic.m`: optional original synthetic-pixel PSD diagnostic; `FigS_NC_PSD_Diagnostic.png/pdf`. Its same-sample validation proxy is a numerical diagnostic, distinct from the independent-test merging analysis.
- `Test_Revision_Core(outputDir)`: 16 numerical checks, including PSD feasibility, decomposition preservation, and weighted-averaging behavior.
- `Example_NC.m`: quick-start example (README example, WA merging and a figure); base MATLAB, about one second. This is the file opened by the MATLAB Online button.
- `Draw_README_Hero.m`: draws the header figure of this README (`figures/README_hero.png/pdf`) from a synthetic example with `NC.m` and `WA.m`.
- `boxplot_base.m`: base-MATLAB box plot used by `Sim_WA_Comparison.m` when `boxplot` is unavailable.

All NC experiments call the single current `NC.m` implementation. The four covariance-level scripts retain the original experimental designs, but now use the current NC optimizer and its default residual PSD feasibility map. Their newly calculated values and figures can differ from the originally submitted Figures 1–4. For the historical pre-revision NC implementation and experiment sources, see source commit `1cb6c536a2f67724b4d23942228a6f100c00474e` (8 July 2026) in `steelpl/n-tuple-collocation`; the current file tree contains no separate submitted NC estimator. `WA_Submitted.m` remains the original ridge/backslash WA rule for the covariance-level WA comparison; additional paired experiments use current `WA.m`. TC, TCH and the covariance generator are unchanged from that source. The WA plotting script includes a display-only correction that preserves missing groups and method colors.

The paired experiments call the current `NC.m`/`WA.m`, add unit-gain independent-test comparisons, and retain every attempted realization. Their numerical values answer different experimental questions and should not be interchanged with the original figures. All current stages use NC.m; the covariance-level WA experiment retains WA_Submitted.m, while the paired experiment uses current WA.m.

The paired-experiment figure filenames in `09_publication_artifacts/` are:

- `Figure_R1_Variance_RMSE_alpha_0`: variance accuracy with signal–error orthogonality.
- `Figure_R1_Variance_RMSE_alpha_0p3`: deliberate signal–error correlation diagnostic.
- `Figure_R2_Heldout_Merging`: independent-test weighted-averaging MSE.
- `Figure_R3_Stress_Feasibility_and_PSD_Cost`: severe-correlation feasibility and PSD-map cost.
- `Figure_R4_Initialization_and_Eigenfloor` and `Figure_R4b_Initialization`: numerical sensitivity.
- `Figure_R5_Merging_Controls`: equal-weight and known-error-covariance controls.
- `Figure_R6_Paired_Seasonal_Change`: paired seasonal-minus-stationary differences.
- `Graphical_Abstract_NC`: conceptual graphical abstract.

`R1`–`R6` are filename identifiers, not final manuscript numbering. Supplementary CSVs include complete denominators, method contrasts, initialization/floor settings, and the p=2/p=3 nonuniqueness examples. Figure exports use MATLAB throughout: the paired figures use 600-dpi PNG, vector PDF and editable FIG; the graphical abstract uses 300-dpi PNG, vector PDF and FIG. `JoHFigureStyle.m` controls the common paired-figure fonts, palette and single legend.

To audit or regenerate figures from a completed integrated run:

```matlab
Run_All_Synthetic(saved,struct('mode','audit'));
p = Run_All_Synthetic(saved,struct('mode','postprocess'));
figureDir = p.publication.artifactDir;
```

To generate only the graphical abstract:

```matlab
Draw_JoH_Graphical_Abstract(fullfile(pwd,'results','graphical_abstract'));
```

## Reproducibility and interpretation

The original four scripts use seed 123. The paired suite uses base seed 20260917, and the sensitivity suite uses 20260918, each advanced by replicate index. Core numerical checks use 83955; the optional original PSD diagnostic uses 20260707. Configurations, source snapshots/hashes, all attempts, summaries, stage timings and the validation report are saved in each integrated run. Full source snapshots remain local. The public gallery records source SHA-256 values and the executed experiment settings.

The paired suite has 36 scenarios, 1095 training and 1095 independent test days, SNR 0.1/3/10 dB, base error correlations 0/0.4/0.99, and signal–error correlation parameters 0/0.3. Accuracy summaries are conditional on available estimates; failure rates retain attempted denominators. Pairwise contrasts use common valid realizations. Confidence intervals quantify Monte Carlo uncertainty across realizations.

The [method and diagnostic guidance above](#how-nc-works) applies throughout the experiments. The supplied TCH implementation is the repository penalty-optimization variant, and its first reconstructed covariance output is used by the experiment scripts.

## Changes for MATLAB Online (2026-12-08)

These changes make the repository run without any toolbox, including in MATLAB Online. The NC, WA, TC, TCH and covariance-generator code is unchanged, and no numerical result changes.

- Added `Example_NC.m`, the README example as a script, with WA merging of the calibrated products and a two-panel figure.
- Added `boxplot_base.m`. `Sim_WA_Comparison.m` calls the toolbox `boxplot` when it is installed and licensed (`exist` and `license('test','Statistics_Toolbox')`), and `boxplot_base.m` otherwise. The fallback draws the same traditional boxes (25th/50th/75th percentiles from `prctile`, whiskers to the most extreme data within 1.5 IQR, no outlier markers) as line objects with the same tags, so the existing colouring and axis code works unchanged.
- `Run_All_Synthetic.m` no longer stops when `boxplot` is missing; it checks for `boxplot_base.m` instead and adds it to the source snapshot of legacy runs.
- No bugs were found or fixed in this step.

Checks on MATLAB R2025b (Windows, Statistics and Machine Learning Toolbox installed, so both branches could be compared):

- `boxplot_base` vs `boxplot` on 150 random cases (1 to 9 groups with gaps in the positions, ties, constant groups, heavy tails, NaN values): line XData/YData max |diff| = 0, with identical tags, object order, colours, line styles and widths. The y-limits that `boxplot_base` sets can differ in degenerate cases with ties; `Sim_WA_Comparison.m` replaces them in `set_adaptive_ylim`.
- `Sim_WA_Comparison.m` with nMC = 50 (original commit 0418fa7 vs this version): MSE and R2 arrays identical (max |diff| = 0) on the toolbox path and with the fallback forced. With the toolbox, all 299 figure line/patch objects are identical to the original. With the fallback forced, the saved `Sim_WA_Comparison.png` is pixel-identical to the toolbox version (0 of 11,827,385 pixels differ).
- `Example_NC.m`: 0.8 s; `matlab.codetools.requiredFilesAndProducts` lists MATLAB only.
- Reduced-replication runner check (`nMC=2`, `nSensitivity=2`, `nLegacy=2`, legacy and publication stages on): completed all 9 stages in 78 s, output audit passed.

## License

The original MIT license is retained in [LICENSE](LICENSE). The SNR helpers are adapted from [snr-opt](https://github.com/steelpl/snr-opt) under its [MIT license](snr_opt_LICENSE.txt).
