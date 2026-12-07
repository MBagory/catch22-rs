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
//! **Status:** the feature names and the [`Features`] type are defined; the
//! computations are being written.
//!
//! ```
//! use catch22::{Features, LONG_NAMES, NAMES};
//!
//! let f = Features::default();
//! for ((name, long), value) in NAMES.iter().zip(LONG_NAMES).zip(f.as_array()) {
//!     println!("{name} ({long}): {value}");
//! }
//! ```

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
#[allow(missing_docs)] // Each field is described by its long name in `LONG_NAMES`.
pub struct Features {
    pub mode_5: f64,
    pub mode_10: f64,
    pub outlier_timing_pos: f64,
    pub outlier_timing_neg: f64,
    pub acf_timescale: f64,
    pub acf_first_min: f64,
    pub low_freq_power: f64,
    pub median_freq: f64,
    pub forecast_error: f64,
    pub whiten_timescale: f64,
    pub high_fluctuation: f64,
    pub stretch_high: f64,
    pub stretch_decreasing: f64,
    pub entropy_pairs: f64,
    pub ami2: f64,
    pub trev: f64,
    pub ami_timescale: f64,
    pub transition_variance: f64,
    pub periodicity: f64,
    pub embedding_dist: f64,
    pub rs_range: f64,
    pub dfa: f64,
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
