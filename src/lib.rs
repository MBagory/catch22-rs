//! The catch22 time-series features (CAnonical Time-series CHaracteristics) in Rust,
//! as defined in:
//!
//! > C. H. Lubba, S. S. Sethi, P. Knaute, S. R. Schultz, B. D. Fulcher, N. S. Jones.
//! > *catch22: CAnonical Time-series CHaracteristics.* Data Mining and Knowledge
//! > Discovery 33, 1821–1852 (2019). <https://doi.org/10.1007/s10618-019-00647-x>
//!
//! catch22 is a set of 22 features, selected from 4,791 candidate features, that
//! describe the shape and dynamics of an evenly sampled series: its distribution,
//! autocorrelation, spectrum, fluctuations and symbolic patterns. The series is
//! z-normalized first, so the features do not depend on its level or scale.
//!
//! [`compute`] returns NaN for a feature the series cannot define (too short, constant).
//! [`compute_masked`] returns fixed values there instead, the convention of catch22's
//! published values.
//!
//! ```
//! use catch22::{LONG_NAMES, NAMES};
//!
//! let series: Vec<f64> = (0..200).map(|i| (f64::from(i) * 0.3).sin()).collect();
//! let f = catch22::compute(&series);
//! assert!(f.mode_5.is_finite());
//! for ((name, long), value) in NAMES.iter().zip(LONG_NAMES).zip(f.as_array()) {
//!     println!("{name} ({long}): {value}");
//! }
//! ```

mod features;
mod fft;
mod stats;

use features::Fluctuation;

// The README's examples compile as doctests.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;

/// Short names of the 22 features, in the order of [`Features::as_array`] (the order catch22
/// outputs them).
pub const NAMES: [&str; 22] = [
    "mode_5",
    "mode_10",
    "outlier_timing_pos",
    "outlier_timing_neg",
    "acf_timescale",
    "acf_first_min",
    "low_freq_power",
    "median_freq",
    "forecast_error",
    "whiten_timescale",
    "high_fluctuation",
    "stretch_high",
    "stretch_decreasing",
    "entropy_pairs",
    "ami2",
    "trev",
    "ami_timescale",
    "transition_variance",
    "periodicity",
    "embedding_dist",
    "rs_range",
    "dfa",
];

/// Long names of the 22 features, in the order of [`NAMES`], as the current catch22 names
/// them; six differ from the 2019 paper, whose features were revised since.
pub const LONG_NAMES: [&str; 22] = [
    "DN_HistogramMode_5",
    "DN_HistogramMode_10",
    "DN_OutlierInclude_p_001_mdrmd",
    "DN_OutlierInclude_n_001_mdrmd",
    "CO_FirstCrossing_acf_1e_pointOfCrossing",
    "CO_FirstMin_ac",
    "SP_Summaries_fft_area_5_1",
    "SP_Summaries_fft_wq_50",
    "FC_LocalSimple_mean3_stde",
    "FC_LocalSimple_mean1_taurat",
    "MD_pNN_pnn40",
    "SB_BinaryStats_mean_longstretch1",
    "SB_BinaryStats_diff_longstretch0",
    "SB_MotifThree_quantile_hh",
    "CO_HistogramAMI_even_5bin_ami2",
    "CO_trev_1_num",
    "IN_AutoMutualInfoStats_40_gaussian_fmmi",
    "SB_TransitionMatrix_quantile_3_ac_sumdiagcov",
    "PD_PeriodicityWang_th0_01",
    "CO_Embed2_Dist_tau_d_expfit_meandiff",
    "SC_FluctAnal_2_rsrangefit_50_1_logi_prop_r1",
    "SC_FluctAnal_2_dfa_50_1_2_logi_prop_r1",
];

/// The 22 features of one series, named as in [`NAMES`].
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Features {
    /// Mode of the 5-bin histogram.
    pub mode_5: f64,
    /// Mode of the 10-bin histogram.
    pub mode_10: f64,
    /// When values above the mean occur, as thresholds rise: median position in `[−1, 1]`.
    pub outlier_timing_pos: f64,
    /// When values below the mean occur, as thresholds fall: median position in `[−1, 1]`.
    pub outlier_timing_neg: f64,
    /// First lag where the autocorrelation drops below 1/e, interpolated.
    pub acf_timescale: f64,
    /// First local minimum of the autocorrelation (lag).
    pub acf_first_min: f64,
    /// Share of the power in the lowest fifth of the frequencies.
    pub low_freq_power: f64,
    /// Median angular frequency of the power spectrum (rad/sample).
    pub median_freq: f64,
    /// Standard deviation of the error of a forecast by the mean of the previous 3 values.
    pub forecast_error: f64,
    /// Ratio of the first zero crossings of the autocorrelation, first differences to series.
    pub whiten_timescale: f64,
    /// Share of successive differences larger than 0.04 standard deviations.
    pub high_fluctuation: f64,
    /// Longest stretch of consecutive values above the mean.
    pub stretch_high: f64,
    /// Longest stretch of consecutive steps that do not increase.
    pub stretch_decreasing: f64,
    /// Entropy of successive pairs in a 3-symbol equiprobable coding (nats).
    pub entropy_pairs: f64,
    /// Automutual information at lag 2 from a 5-bin histogram, bias-corrected (nats).
    pub ami2: f64,
    /// Time-reversal asymmetry: mean cube of the successive differences.
    pub trev: f64,
    /// First local minimum of the Gaussian automutual information, lags up to 40.
    pub ami_timescale: f64,
    /// Trace of the covariance of the 3-symbol transition matrix.
    pub transition_variance: f64,
    /// Lag of the first significant autocovariance peak after detrending (Wang et al.); 0 if none.
    pub periodicity: f64,
    /// Mismatch between successive distances in a 2-D delay embedding and an exponential fit.
    pub embedding_dist: f64,
    /// Share of timescales in the first regime of rescaled-range fluctuation scaling.
    pub rs_range: f64,
    /// Share of timescales in the first regime of detrended fluctuation scaling.
    pub dfa: f64,
}

/// Computes the 22 features of an evenly sampled series.
///
/// All are NaN when the series is empty or holds a NaN or an infinity. A feature the series
/// cannot define is NaN: all of them for a constant series, and some for short ones (for
/// example `rs_range` below 40 values and `dfa` below 79).
#[must_use]
pub fn compute(series: &[f64]) -> Features {
    let Some(&first) = series.first() else {
        return Features::from_array([f64::NAN; 22]);
    };
    #[allow(clippy::float_cmp)] // Constant means exactly equal values.
    if series.iter().any(|v| !v.is_finite()) || series.iter().all(|&v| v == first) {
        return Features::from_array([f64::NAN; 22]);
    }
    let z = stats::zscore(series);
    let z = z.as_slice();
    let acf = fft::autocorrelation(z);
    let acf = acf.as_slice();
    Features {
        mode_5: features::histogram_mode(z, 5),
        mode_10: features::histogram_mode(z, 10),
        outlier_timing_pos: features::outlier_timing(z, 1.0),
        outlier_timing_neg: features::outlier_timing(z, -1.0),
        acf_timescale: features::acf_timescale(acf),
        acf_first_min: features::acf_first_min(acf),
        low_freq_power: features::low_freq_power(z),
        median_freq: features::median_freq(z),
        forecast_error: features::forecast_error(z),
        whiten_timescale: features::whiten_timescale(z, acf),
        high_fluctuation: features::high_fluctuation(z),
        stretch_high: features::stretch_high(z),
        stretch_decreasing: features::stretch_decreasing(z),
        entropy_pairs: features::entropy_pairs(z),
        ami2: features::ami2(z),
        trev: features::trev(z),
        ami_timescale: features::ami_timescale(z),
        transition_variance: features::transition_variance(z, acf),
        periodicity: features::periodicity(z),
        embedding_dist: features::embedding_dist(z, acf),
        rs_range: features::fluctuation_scaling(z, 1, Fluctuation::Range),
        dfa: features::fluctuation_scaling(z, 2, Fluctuation::Dfa),
    }
}

/// Computes the features like [`compute`], then replaces each NaN by a fixed value that
/// depends only on the length `n`: `n − 1` for `acf_timescale`, `n` for `acf_first_min`,
/// `min(40, ⌈n/2⌉)` for `ami_timescale`, 1/9 for `transition_variance`, a function of `n`
/// for `embedding_dist`, 1 for `low_freq_power`, `rs_range` and `dfa`, and 0 for the others.
///
/// An empty series, or one holding a NaN or an infinity, still gives all NaN.
#[must_use]
pub fn compute_masked(series: &[f64]) -> Features {
    let features = compute(series);
    if series.is_empty() || series.iter().any(|v| !v.is_finite()) {
        return features;
    }
    let n = series.len() as f64;
    let mut masks = [0.0; 22];
    masks[4] = n - 1.0;
    masks[5] = n;
    masks[6] = 1.0;
    masks[16] = 40.0_f64.min(series.len().div_ceil(2) as f64);
    masks[17] = 1.0 / 9.0;
    let spread = if n > 2.0 {
        (n - 2.0) / (std::f64::consts::SQRT_2 * ((n - 1.0) / n).sqrt())
    } else {
        0.0
    };
    masks[19] = 1.0 / (std::f64::consts::SQRT_2 * 0.001) + spread;
    masks[20] = 1.0;
    masks[21] = 1.0;
    let mut values = features.as_array();
    for (v, mask) in values.iter_mut().zip(masks) {
        if v.is_nan() {
            *v = mask;
        }
    }
    Features::from_array(values)
}

impl Features {
    /// The features as an array, in the order of [`NAMES`].
    #[must_use]
    pub fn as_array(&self) -> [f64; 22] {
        [
            self.mode_5,
            self.mode_10,
            self.outlier_timing_pos,
            self.outlier_timing_neg,
            self.acf_timescale,
            self.acf_first_min,
            self.low_freq_power,
            self.median_freq,
            self.forecast_error,
            self.whiten_timescale,
            self.high_fluctuation,
            self.stretch_high,
            self.stretch_decreasing,
            self.entropy_pairs,
            self.ami2,
            self.trev,
            self.ami_timescale,
            self.transition_variance,
            self.periodicity,
            self.embedding_dist,
            self.rs_range,
            self.dfa,
        ]
    }

    fn from_array(a: [f64; 22]) -> Self {
        let [
            mode_5,
            mode_10,
            outlier_timing_pos,
            outlier_timing_neg,
            acf_timescale,
            acf_first_min,
            low_freq_power,
            median_freq,
            forecast_error,
            whiten_timescale,
            high_fluctuation,
            stretch_high,
            stretch_decreasing,
            entropy_pairs,
            ami2,
            trev,
            ami_timescale,
            transition_variance,
            periodicity,
            embedding_dist,
            rs_range,
            dfa,
        ] = a;
        Self {
            mode_5,
            mode_10,
            outlier_timing_pos,
            outlier_timing_neg,
            acf_timescale,
            acf_first_min,
            low_freq_power,
            median_freq,
            forecast_error,
            whiten_timescale,
            high_fluctuation,
            stretch_high,
            stretch_decreasing,
            entropy_pairs,
            ami2,
            trev,
            ami_timescale,
            transition_variance,
            periodicity,
            embedding_dist,
            rs_range,
            dfa,
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn names_are_unique() {
        for names in [NAMES, LONG_NAMES] {
            let mut sorted = names.to_vec();
            sorted.sort_unstable();
            sorted.dedup();
            assert_eq!(sorted.len(), 22);
        }
    }

    #[test]
    fn constant_series_is_masked() {
        let f = compute(&[0.25; 70]);
        assert!(f.as_array().iter().all(|v| v.is_nan()));
        let m = compute_masked(&[0.25; 70]);
        assert_eq!(m.acf_timescale, 69.0);
        assert_eq!(m.acf_first_min, 70.0);
        assert_eq!(m.ami_timescale, 35.0);
        assert!((m.embedding_dist - 755.537_218_376_158).abs() < 1e-9);
        let one = compute_masked(&[0.1]);
        assert!((one.embedding_dist - 707.106_781_186_547_4).abs() < 1e-9);
        assert_eq!(one.ami_timescale, 1.0);
    }

    #[test]
    fn invalid_input_is_never_masked() {
        for series in [&[][..], &[1.0, f64::NAN, 2.0], &[1.0, f64::INFINITY]] {
            assert!(compute_masked(series).as_array().iter().all(|v| v.is_nan()));
        }
    }

    #[test]
    fn from_array_inverts_as_array() {
        let a: [f64; 22] = std::array::from_fn(|i| f64::from(u8::try_from(i).unwrap()));
        assert_eq!(Features::from_array(a).as_array(), a);
    }

    #[test]
    fn as_array_follows_names() {
        // Each field set to its index: the array must come back in order.
        let mut f = Features::default();
        let fields: [&mut f64; 22] = [
            &mut f.mode_5,
            &mut f.mode_10,
            &mut f.outlier_timing_pos,
            &mut f.outlier_timing_neg,
            &mut f.acf_timescale,
            &mut f.acf_first_min,
            &mut f.low_freq_power,
            &mut f.median_freq,
            &mut f.forecast_error,
            &mut f.whiten_timescale,
            &mut f.high_fluctuation,
            &mut f.stretch_high,
            &mut f.stretch_decreasing,
            &mut f.entropy_pairs,
            &mut f.ami2,
            &mut f.trev,
            &mut f.ami_timescale,
            &mut f.transition_variance,
            &mut f.periodicity,
            &mut f.embedding_dist,
            &mut f.rs_range,
            &mut f.dfa,
        ];
        for (i, v) in fields.into_iter().enumerate() {
            *v = f64::from(u8::try_from(i).unwrap());
        }
        let expected: Vec<f64> = (0..22u8).map(f64::from).collect();
        assert_eq!(f.as_array().to_vec(), expected);
    }
}
