# catch22-rs

[![CI](https://github.com/MBagory/catch22-rs/actions/workflows/ci.yml/badge.svg)](https://github.com/MBagory/catch22-rs/actions/workflows/ci.yml)
[![License: Apache-2.0](https://img.shields.io/badge/license-Apache--2.0-blue.svg)](LICENSE)
[![OpenSSF Scorecard](https://api.scorecard.dev/projects/github.com/MBagory/catch22-rs/badge)](https://scorecard.dev/viewer/?uri=github.com/MBagory/catch22-rs)
[![MSRV](https://img.shields.io/badge/rust-1.85%2B-orange.svg)](Cargo.toml)

The **catch22** time-series features (CAnonical Time-series CHaracteristics) in Rust.

catch22 is a set of 22 features, selected from 4,791 candidate features, that describe the shape and dynamics of an evenly sampled series: its distribution, autocorrelation, spectrum, fluctuations and symbolic patterns. The series is z-normalized first, so the features do not depend on its level or scale.

## Features

| Short name | Long name | What it measures |
| --- | --- | --- |
| `mode_5` | `DN_HistogramMode_5` | Mode of the 5-bin histogram |
| `mode_10` | `DN_HistogramMode_10` | Mode of the 10-bin histogram |
| `outlier_timing_pos` | `DN_OutlierInclude_p_001_mdrmd` | When positive outliers occur |
| `outlier_timing_neg` | `DN_OutlierInclude_n_001_mdrmd` | When negative outliers occur |
| `acf_timescale` | `CO_FirstCrossing_acf_1e_pointOfCrossing` | First crossing of 1/e by the autocorrelation |
| `acf_first_min` | `CO_FirstMin_ac` | First minimum of the autocorrelation |
| `low_freq_power` | `SP_Summaries_fft_area_5_1` | Power in the lowest fifth of frequencies |
| `median_freq` | `SP_Summaries_fft_wq_50` | Median frequency of the power spectrum |
| `forecast_error` | `FC_LocalSimple_mean3_stde` | Error of a 3-sample mean forecast |
| `whiten_timescale` | `FC_LocalSimple_mean1_taurat` | Change in correlation length after differencing |
| `high_fluctuation` | `MD_pNN_pnn40` | Share of successive differences above 0.04 standard deviations |
| `stretch_high` | `SB_BinaryStats_mean_longstretch1` | Longest stretch above the mean |
| `stretch_decreasing` | `SB_BinaryStats_diff_longstretch0` | Longest stretch of decreases |
| `entropy_pairs` | `SB_MotifThree_quantile_hh` | Entropy of successive pairs in a 3-symbol coding |
| `ami2` | `CO_HistogramAMI_even_5bin_ami2` | Automutual information at lag 2, 5-bin histogram |
| `trev` | `CO_trev_1_num` | Time-reversal asymmetry at lag 1 |
| `ami_timescale` | `IN_AutoMutualInfoStats_40_gaussian_fmmi` | First minimum of the automutual information |
| `transition_variance` | `SB_TransitionMatrix_quantile_3_ac_sumdiagcov` | Trace of the covariance of a 3-symbol transition matrix |
| `periodicity` | `PD_PeriodicityWang_th0_01` | Periodicity measure of Wang et al. |
| `embedding_dist` | `CO_Embed2_Dist_tau_d_expfit_meandiff` | Exponential fit to distances in a 2-D delay embedding |
| `rs_range` | `SC_FluctAnal_2_rsrangefit_50_1_logi_prop_r1` | Rescaled-range fluctuation scaling |
| `dfa` | `SC_FluctAnal_2_dfa_50_1_2_logi_prop_r1` | Detrended fluctuation scaling |

## Usage

```toml
[dependencies]
catch22 = { git = "https://github.com/MBagory/catch22-rs" }
```

```rust
use catch22::NAMES;

let series: Vec<f64> = (0..500).map(|i| (f64::from(i) * 0.1).sin()).collect();
let features = catch22::compute(&series);
for (name, value) in NAMES.iter().zip(features.as_array()) {
    println!("{name}: {value}");
}
```

- `compute` returns NaN for a feature the series cannot define: all 22 for a constant series, and some for short ones (`rs_range` below 40 values, `dfa` below 79).
- `compute_masked` returns fixed values there instead (for example 0, or the series length for `acf_first_min`), as catch22's published values do.
- Both return all NaN for an empty series or one holding a NaN or an infinity.

The series must be evenly sampled. One million values take about 2.5 s on one core (O(n log n)).

## Accuracy

`tests/reference.json` holds reference values for 38 series: 10 generated kinds (noise, AR(1), random walk, sine, sawtooth, logistic map, square wave, spikes, steps, trend) of 100, 1,000 and 10,000 values, and edge cases (short, constant, NaN, large offset, tiny scale). Every feature matches within 1e-9 relative.

## Citing

If you use catch22, cite the paper:

> C. H. Lubba, S. S. Sethi, P. Knaute, S. R. Schultz, B. D. Fulcher, N. S. Jones. *catch22: CAnonical Time-series CHaracteristics.* Data Mining and Knowledge Discovery 33, 1821–1852 (2019). <https://doi.org/10.1007/s10618-019-00647-x>

To cite this implementation, use [CITATION.cff](CITATION.cff).

## License

[Apache License 2.0](LICENSE). Contributions are accepted under the same license (section 5 of the license).
