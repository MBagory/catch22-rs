//! The 22 features. Each takes the z-normalized series (at least 2 values, not constant).

use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::f64::consts::PI;

use crate::fft::{autocorrelation, lag_sums, power_spectrum};
use crate::stats::{
    auto_bins, bin_of, histogram_counts, histogram_edges, linear_fit, longest_run, mean, median,
    std_dev, three_symbols,
};

/// Mode of a `bins`-bin histogram: the mean of the centres of the fullest bins.
pub(crate) fn histogram_mode(z: &[f64], bins: usize) -> f64 {
    let edges = histogram_edges(z, bins);
    let counts = histogram_counts(z, &edges);
    let top = counts.iter().copied().max().unwrap_or(0);
    let (mut sum, mut tied) = (0.0, 0.0);
    for (k, &c) in counts.iter().enumerate() {
        if c == top {
            sum += (edges[k] + edges[k + 1]) / 2.0;
            tied += 1.0;
        }
    }
    sum / tied
}

/// Timing of outliers (`sign` +1: above the mean, −1: below): over thresholds rising in steps
/// of 0.01, the median of the median position (in `[−1, 1]`) of the values above each one.
pub(crate) fn outlier_timing(z: &[f64], sign: f64) -> f64 {
    let w: Vec<f64> = z.iter().map(|v| sign * v).collect();
    let top = w.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if top < 0.01 {
        return 0.0;
    }
    let positive = w.iter().filter(|&&v| v >= 0.0).count() as f64;
    let thresholds = (top / 0.01 + 1.0) as usize;
    // 1-based positions, largest values first.
    let mut order: Vec<usize> = (1..=w.len()).collect();
    order.sort_by(|&a, &b| w[b - 1].total_cmp(&w[a - 1]));
    let count = |theta: f64| order.partition_point(|&i| w[i - 1] >= theta);
    // The last threshold still exceeded by more than 2 % of the non-negative values.
    let last = (0..thresholds)
        .rev()
        .find(|&j| ((count(j as f64 * 0.01) as f64 - 1.0) * 100.0) / positive > 2.0)
        .unwrap_or(0);
    // Lowering the threshold only adds positions: keep their running median in two heaps.
    let (mut low, mut high) = (BinaryHeap::new(), BinaryHeap::new());
    let half = z.len() as f64 / 2.0;
    let mut added = 0;
    let mut timings = Vec::with_capacity(last + 1);
    for j in (0..=last).rev() {
        let theta = j as f64 * 0.01;
        while added < order.len() && w[order[added] - 1] >= theta {
            let p = order[added];
            if low.peek().is_none_or(|&l| p <= l) {
                low.push(p);
            } else {
                high.push(Reverse(p));
            }
            if low.len() > high.len() + 1 {
                high.push(Reverse(low.pop().unwrap_or_default()));
            } else if high.len() > low.len() {
                low.push(high.pop().map_or(0, |Reverse(h)| h));
            }
            added += 1;
        }
        let lower = low.peek().copied().unwrap_or_default() as f64;
        let median = if low.len() > high.len() {
            lower
        } else {
            (high.peek().map_or(0, |&Reverse(h)| h) as f64 + lower) / 2.0
        };
        timings.push(median / half - 1.0);
    }
    median(&timings)
}

/// First lag where the autocorrelation `r` (of `m` lags) drops below `threshold`, interpolated
/// linearly; `m − 1` if it never does.
fn first_crossing(r: &[f64], threshold: f64) -> f64 {
    let m = r.len();
    if m < 2 {
        return f64::NAN;
    }
    if !r[0].is_finite() {
        return f64::NAN;
    }
    match (1..m).find(|&k| r[k] < threshold) {
        Some(k) => (k - 1) as f64 + (r[k - 1] - threshold) / (r[k - 1] - r[k]),
        None => (m - 1) as f64,
    }
}

/// First crossing of 1/e by the autocorrelation.
pub(crate) fn acf_timescale(acf: &[f64]) -> f64 {
    first_crossing(acf, 1.0 / 1f64.exp())
}

/// First local minimum of the autocorrelation; `n` if there is none.
pub(crate) fn acf_first_min(r: &[f64]) -> f64 {
    let n = r.len();
    if n < 3 {
        return f64::NAN;
    }
    (1..n - 1)
        .find(|&k| r[k] < r[k - 1] && r[k] < r[k + 1])
        .unwrap_or(n) as f64
}

/// Power in the lowest fifth of the frequency bins (a fraction of the total, about 1).
pub(crate) fn low_freq_power(z: &[f64]) -> f64 {
    if z.len() <= 2 {
        return f64::NAN;
    }
    let (power, freq) = power_spectrum(z);
    let sum: f64 = power[..power.len() / 5].iter().sum();
    sum * (freq[1] - freq[0])
}

/// Angular frequency (rad/sample) below which half the power lies.
pub(crate) fn median_freq(z: &[f64]) -> f64 {
    if z.len() <= 2 {
        return f64::NAN;
    }
    let (power, freq) = power_spectrum(z);
    let half = 0.5 * power.iter().sum::<f64>();
    let mut cumulative = 0.0;
    for (p, f) in power.iter().zip(&freq) {
        cumulative += p;
        if cumulative >= half {
            return *f;
        }
    }
    f64::NAN
}

/// Standard deviation of the errors of a forecast by the mean of the previous 3 values.
pub(crate) fn forecast_error(z: &[f64]) -> f64 {
    if z.len() <= 3 {
        return f64::NAN;
    }
    let errors: Vec<f64> = z
        .windows(4)
        .map(|w| w[3] - (w[0] + w[1] + w[2]) / 3.0)
        .collect();
    std_dev(&errors)
}

/// Ratio of the first zero crossings of the autocorrelation of the first differences and of
/// the series.
pub(crate) fn whiten_timescale(z: &[f64], acf: &[f64]) -> f64 {
    let diffs: Vec<f64> = z.windows(2).map(|w| w[1] - w[0]).collect();
    let a = first_crossing(&autocorrelation(&diffs), 0.0);
    let b = first_crossing(acf, 0.0);
    if b == 0.0 || !b.is_finite() {
        return f64::NAN;
    }
    a / b
}

/// Share of successive differences larger than 0.04 standard deviations.
pub(crate) fn high_fluctuation(z: &[f64]) -> f64 {
    let large = z
        .windows(2)
        .filter(|w| (w[1] - w[0]).abs() * 1000.0 > 40.0)
        .count();
    large as f64 / (z.len() - 1) as f64
}

/// Longest stretch of consecutive values above the mean.
pub(crate) fn stretch_high(z: &[f64]) -> f64 {
    let m = mean(z);
    longest_run(z.iter().map(|v| v - m > 0.0), true)
}

/// Longest stretch of consecutive steps that do not increase.
pub(crate) fn stretch_decreasing(z: &[f64]) -> f64 {
    longest_run(z.windows(2).map(|w| w[1] - w[0] > 0.0), false)
}

/// Entropy (nats) of successive symbol pairs in the 3-symbol equiprobable coding, with a
/// small-sample correction.
pub(crate) fn entropy_pairs(z: &[f64]) -> f64 {
    let symbols = three_symbols(z);
    let mut counts = [[0_usize; 3]; 3];
    for w in symbols.windows(2) {
        counts[w[0]][w[1]] += 1;
    }
    let pairs = z.len() as f64 - 1.0;
    let (mut h, mut used) = (0.0, 0_i32);
    for row in &counts {
        let mut row_h = 0.0;
        for &c in row {
            let p = c as f64 / pairs;
            if p > 0.0 {
                row_h -= p * p.ln();
                used += 1;
            }
        }
        h += row_h;
    }
    let df = used - 5;
    if df > 0 {
        h += f64::from(df) / (2.0 * pairs);
    }
    h
}

/// Automutual information (nats) at lag 2 from a 5-bin histogram, bias-corrected.
pub(crate) fn ami2(z: &[f64]) -> f64 {
    const LAG: usize = 2;
    if z.len() <= LAG {
        return f64::NAN;
    }
    let edges = histogram_edges(z, 5);
    let bins = edges.len() - 1;
    let mut joint = vec![vec![0.0; bins]; bins];
    let pairs = z.len() - LAG;
    for t in 0..pairs {
        if let (Some(i), Some(j)) = (bin_of(&edges, z[t]), bin_of(&edges, z[t + LAG])) {
            joint[i][j] += 1.0;
        }
    }
    let mut total = 0.0;
    for j in 0..bins {
        for row in &joint {
            total += row[j];
        }
    }
    for row in &mut joint {
        for p in row.iter_mut() {
            *p /= total;
        }
    }
    let px: Vec<f64> = joint.iter().map(|row| row.iter().sum()).collect();
    let py: Vec<f64> = (0..bins)
        .map(|j| joint.iter().map(|row| row[j]).sum())
        .collect();
    let (mut info, mut cells) = (0.0, 0.0);
    for j in 0..bins {
        for (i, row) in joint.iter().enumerate() {
            let p = row[j];
            if p > 0.0 {
                info += p * (p / px[i] / py[j]).ln();
                cells += 1.0;
            }
        }
    }
    let used = |m: &[f64]| m.iter().filter(|&&p| p > 0.0).count() as f64;
    info - (cells - used(&px) - used(&py) + 1.0) / (2.0 * pairs as f64)
}

/// Time-reversal asymmetry: the mean cube of the successive differences.
pub(crate) fn trev(z: &[f64]) -> f64 {
    let cubes: Vec<f64> = z.windows(2).map(|w| (w[1] - w[0]).powi(3)).collect();
    mean(&cubes)
}

/// Pearson correlation between the series and itself shifted by `lag`.
fn lagged_correlation(z: &[f64], lag: usize) -> f64 {
    let (a, b) = (&z[..z.len() - lag], &z[lag..]);
    let (ma, mb) = (mean(a), mean(b));
    let (mut sab, mut saa, mut sbb) = (0.0, 0.0, 0.0);
    for (x, y) in a.iter().zip(b) {
        let (da, db) = (x - ma, y - mb);
        sab += da * db;
        saa += da * da;
        sbb += db * db;
    }
    sab / (saa * sbb).sqrt()
}

/// First local minimum of the Gaussian automutual information over lags up to 40.
pub(crate) fn ami_timescale(z: &[f64]) -> f64 {
    let max_lag = 40.min(z.len().div_ceil(2));
    if max_lag < 3 {
        return max_lag as f64;
    }
    let ami: Vec<f64> = (0..=max_lag)
        .map(|k| {
            if k == 0 {
                return f64::NAN;
            }
            let r = lagged_correlation(z, k);
            // An undefined correlation counts as the largest information.
            -0.5 * (1.0 - r * r).max(1e-12).ln()
        })
        .collect();
    (2..max_lag)
        .find(|&k| ami[k] < ami[k - 1] && ami[k] < ami[k + 1])
        .unwrap_or(max_lag) as f64
}

/// Modified Bessel function of the first kind, order 0 (power series).
fn bessel_i0(x: f64) -> f64 {
    let q = (x / 2.0) * (x / 2.0);
    let (mut sum, mut term) = (1.0, 1.0);
    for k in 1..500 {
        let k = f64::from(k);
        term *= q / (k * k);
        sum += term;
        if term < 1e-17 * sum {
            break;
        }
    }
    sum
}

/// Low-pass filters (windowed sinc, Kaiser β = 5, 10·q taps each side) and keeps one sample in
/// `q`.
fn downsample(u: &[f64], q: usize) -> Vec<f64> {
    let k = 10 * q;
    let qf = q as f64;
    let mut h: Vec<f64> = (0..=2 * k)
        .map(|idx| {
            let j = idx as f64 - k as f64;
            let ideal = if j == 0.0 {
                1.0 / qf
            } else {
                let t = j / qf;
                (PI * t).sin() / (PI * t) / qf
            };
            let r = j / k as f64;
            ideal * (bessel_i0(5.0 * (1.0 - r * r).sqrt()) / bessel_i0(5.0))
        })
        .collect();
    let sum: f64 = h.iter().sum();
    for v in &mut h {
        *v /= sum;
    }
    let m = u.len();
    (0..m.div_ceil(q))
        .map(|i| {
            let c = i * q;
            (c.saturating_sub(k)..=(c + k).min(m - 1))
                .map(|t| u[t] * h[c + k - t])
                .sum()
        })
        .collect()
}

/// Trace of the covariance of the transition matrix between 3 equiprobable symbols, after
/// downsampling by the first zero crossing of the autocorrelation (at most `n/50`).
pub(crate) fn transition_variance(z: &[f64], r: &[f64]) -> f64 {
    let n = z.len();
    let tau = (1..n).find(|&k| r[k] < 0.0).unwrap_or(n - 1).min(n / 50);
    let downsampled;
    let u = if tau > 1 {
        downsampled = downsample(z, tau);
        &downsampled
    } else {
        z
    };
    if u.len() < 2 {
        return f64::NAN;
    }
    let symbols = three_symbols(u);
    let mut t = [[0.0; 3]; 3];
    for w in symbols.windows(2) {
        t[w[0]][w[1]] += 1.0;
    }
    let steps = (u.len() - 1) as f64;
    (0..3)
        .map(|b| {
            let col = [t[0][b] / steps, t[1][b] / steps, t[2][b] / steps];
            let m = (col[0] + col[1] + col[2]) / 3.0;
            col.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / 2.0
        })
        .sum()
}

/// Least-squares cubic spline with one interior knot at `⌊n/2⌋ − 1`, evaluated at `0 … n − 1`.
fn spline_fit(z: &[f64]) -> Vec<f64> {
    let n = z.len();
    let last = (n - 1) as f64;
    let knot = (n / 2 - 1) as f64 / last;
    let basis = |i: usize| {
        let t = i as f64 / last;
        let c = (t - knot).max(0.0);
        [1.0, t, t * t, t * t * t, c * c * c]
    };
    // Normal equations, solved by Gaussian elimination with partial pivoting.
    let mut a = [[0.0; 6]; 5];
    for (i, &zi) in z.iter().enumerate() {
        let phi = basis(i);
        for r in 0..5 {
            for c in 0..5 {
                a[r][c] += phi[r] * phi[c];
            }
            a[r][5] += phi[r] * zi;
        }
    }
    for col in 0..5 {
        let pivot = (col..5)
            .max_by(|&x, &y| a[x][col].abs().total_cmp(&a[y][col].abs()))
            .unwrap_or(col);
        a.swap(col, pivot);
        let pivot_row = a[col];
        for row in &mut a[col + 1..] {
            let f = row[col] / pivot_row[col];
            for (v, p) in row[col..].iter_mut().zip(&pivot_row[col..]) {
                *v -= f * p;
            }
        }
    }
    let mut coef = [0.0; 5];
    for row in (0..5).rev() {
        let s: f64 = (row + 1..5).map(|c| a[row][c] * coef[c]).sum();
        coef[row] = (a[row][5] - s) / a[row][row];
    }
    (0..n)
        .map(|i| basis(i).iter().zip(&coef).map(|(p, c)| p * c).sum())
        .collect()
}

/// Periodicity (Wang et al., 2007): the lag of the first autocovariance peak, after removing
/// a spline trend, that rises at least 0.01 above the preceding trough; 0 if there is none.
pub(crate) fn periodicity(z: &[f64]) -> f64 {
    let n = z.len();
    if n <= 3 {
        return 0.0;
    }
    let trend = spline_fit(z);
    let u: Vec<f64> = z.iter().zip(&trend).map(|(a, b)| a - b).collect();
    let max_lag = (n as f64 / 3.0).ceil() as usize;
    let acov: Vec<f64> = lag_sums(&u)[..=max_lag]
        .iter()
        .enumerate()
        .map(|(tau, s)| s / (n - tau) as f64)
        .collect();
    let mut trough = None;
    for tau in 2..max_lag {
        let into = acov[tau] - acov[tau - 1];
        let out = acov[tau + 1] - acov[tau];
        if into < 0.0 && out > 0.0 {
            trough = Some(tau);
        } else if into > 0.0 && out < 0.0 {
            if let Some(t) = trough {
                if acov[tau] - acov[t] >= 0.01 && acov[tau] >= 0.0 {
                    return tau as f64;
                }
            }
        }
    }
    0.0
}

/// Mean absolute difference between the distribution of successive distances in a 2-D delay
/// embedding and its fitted exponential.
pub(crate) fn embedding_dist(z: &[f64], r: &[f64]) -> f64 {
    let n = z.len();
    let mut tau = (0..n).find(|&k| r[k] <= 0.0).unwrap_or(n);
    if tau as f64 > n as f64 / 10.0 {
        tau = n / 10;
    }
    if tau + 2 > n {
        return f64::NAN;
    }
    let d: Vec<f64> = (0..n - tau - 1)
        .map(|i| {
            let dx = z[i + 1] - z[i];
            let dy = z[i + tau + 1] - z[i + tau];
            (dx * dx + dy * dy).sqrt()
        })
        .collect();
    let hi = d.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let lo = d.iter().copied().fold(f64::INFINITY, f64::min);
    if hi - lo <= 1e-12 * hi {
        return f64::NAN;
    }
    let scale = mean(&d);
    let bins = auto_bins(&d);
    let edges = histogram_edges(&d, bins);
    let counts = histogram_counts(&d, &edges);
    let total = d.len() as f64;
    let sum: f64 = counts
        .iter()
        .enumerate()
        .map(|(k, &c)| {
            let density = c as f64 / (total * (edges[k + 1] - edges[k]));
            let centre = (edges[k] + edges[k + 1]) / 2.0;
            (density - (1.0 / scale) * (-centre / scale).exp()).abs()
        })
        .sum();
    sum / bins as f64
}

/// How the fluctuation of each window is measured.
#[derive(Clone, Copy)]
pub(crate) enum Fluctuation {
    /// Rescaled range.
    Range,
    /// Detrended fluctuation analysis.
    Dfa,
}

/// Fluctuation analysis of the cumulative sum of every `step`-th value over 50 log-spaced
/// timescales: the share of timescales in the first of two linear regimes, split where the
/// fit is best.
pub(crate) fn fluctuation_scaling(z: &[f64], step: usize, method: Fluctuation) -> f64 {
    let profile: Vec<f64> = z
        .iter()
        .step_by(step)
        .scan(0.0, |acc, v| {
            *acc += v;
            Some(*acc)
        })
        .collect();
    let len = profile.len();
    if len < 10 {
        return f64::NAN;
    }
    let half = len / 2;
    let (lo, hi) = (5f64.ln(), (half as f64).ln());
    let mut scales: Vec<usize> = (0..50)
        .map(|i| (lo + f64::from(i) * (hi - lo) / 49.0).exp().round() as usize)
        .collect();
    scales[49] = half;
    scales.sort_unstable();
    scales.dedup();
    let k = scales.len();
    if k < 8 {
        return f64::NAN;
    }
    let (log_scale, log_fluct): (Vec<f64>, Vec<f64>) = scales
        .iter()
        .map(|&t| {
            let windows = len / t;
            let mut phi = 0.0;
            for w in profile.chunks_exact(t).take(windows) {
                let xs = (1..=t).map(|x| x as f64);
                let (slope, intercept) = linear_fit(xs.clone(), w.iter().copied());
                let residuals = w.iter().zip(xs).map(|(y, x)| y - (slope * x + intercept));
                match method {
                    Fluctuation::Range => {
                        let (mn, mx) = residuals
                            .fold((f64::INFINITY, f64::NEG_INFINITY), |m, e| {
                                (m.0.min(e), m.1.max(e))
                            });
                        phi += (mx - mn) * (mx - mn);
                    }
                    Fluctuation::Dfa => {
                        for e in residuals {
                            phi += e * e;
                        }
                    }
                }
            }
            let f = match method {
                Fluctuation::Range => (phi / windows as f64).sqrt(),
                Fluctuation::Dfa => (phi / (windows * t) as f64).sqrt(),
            };
            ((t as f64).ln(), f.ln())
        })
        .unzip();
    let sse = |range: std::ops::Range<usize>| {
        let (x, y) = (&log_scale[range.clone()], &log_fluct[range]);
        let (slope, intercept) = linear_fit(x.iter().copied(), y.iter().copied());
        x.iter()
            .zip(y)
            .map(|(x, y)| {
                let e = slope * x + intercept - y;
                e * e
            })
            .sum::<f64>()
    };
    let min_size = 8.max((0.25 * k as f64).round() as usize);
    if k < 2 * min_size {
        return f64::NAN;
    }
    // The two regimes share the point at the split.
    let errors: Vec<(usize, f64)> = (min_size..=k - min_size)
        .map(|i| (i, (sse(0..i) + sse(i - 1..k)) / k as f64))
        .collect();
    let best = errors.iter().map(|e| e.1).fold(f64::NAN, f64::min);
    let split = errors
        .iter()
        .find(|e| e.1 <= best * (1.0 + 1e-9))
        .map_or(min_size, |e| e.0);
    split as f64 / k as f64
}
