//! Building blocks shared by several features.

/// Arithmetic mean, summed in order.
pub(crate) fn mean(a: &[f64]) -> f64 {
    a.iter().sum::<f64>() / a.len() as f64
}

/// Sample standard deviation (divisor `m − 1`), two passes. NaN for one value.
pub(crate) fn std_dev(a: &[f64]) -> f64 {
    let m = mean(a);
    let ss: f64 = a.iter().map(|v| (v - m) * (v - m)).sum();
    (ss / (a.len() as f64 - 1.0)).sqrt()
}

/// The series z-normalized with its mean and sample standard deviation.
pub(crate) fn zscore(x: &[f64]) -> Vec<f64> {
    let m = mean(x);
    let s = std_dev(x);
    x.iter().map(|v| (v - m) / s).collect()
}

fn sorted(a: &[f64]) -> Vec<f64> {
    let mut s = a.to_vec();
    s.sort_by(f64::total_cmp);
    s
}

/// Median of values sorted in ascending order.
fn median_sorted(s: &[f64]) -> f64 {
    let m = s.len();
    if m % 2 == 1 {
        s[m / 2]
    } else {
        (s[m / 2] + s[m / 2 - 1]) / 2.0
    }
}

/// Median.
pub(crate) fn median(a: &[f64]) -> f64 {
    median_sorted(&sorted(a))
}

/// Quantile with sorted values at probabilities `(i + 0.5) / m`, interpolated linearly.
fn quantile_sorted(s: &[f64], p: f64) -> f64 {
    let m = s.len() as f64;
    if p < 0.5 / m {
        return s[0];
    }
    if p > 1.0 - 0.5 / m {
        return s[s.len() - 1];
    }
    let r = m * p - 0.5;
    let (lo, hi) = (r.floor(), r.ceil());
    let (a, b) = (s[lo as usize], s[hi as usize]);
    a + (r - lo) * (b - a) / (hi - lo)
}

/// Percentile with the same convention, used for the interquartile range.
fn percentile_sorted(s: &[f64], p: f64) -> f64 {
    let m = s.len();
    let r = m as f64 * p - 0.5;
    if r <= 0.0 {
        return s[0];
    }
    if r >= (m - 1) as f64 {
        return s[m - 1];
    }
    let i = r.floor();
    let f = r - i;
    let i = i as usize;
    if f == 0.0 {
        s[i]
    } else {
        s[i] + f * (s[i + 1] - s[i])
    }
}

/// Equal-width histogram edges: each interior edge and each outer edge sits `1e-6` of a bin
/// width lower (higher for the last edge), so a value on an ideal edge goes to the upper bin.
/// Data constant to within `1e-12` relative get one bin of width 1.
pub(crate) fn histogram_edges(a: &[f64], bins: usize) -> Vec<f64> {
    let lo = a.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = a.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if hi - lo <= 1e-12 * lo.abs().max(hi.abs()) {
        return vec![lo - 0.5, lo + 0.5];
    }
    let w = (hi - lo) / bins as f64;
    let delta = 1e-6 * w;
    let mut edges = Vec::with_capacity(bins + 1);
    edges.push(lo - delta);
    edges.extend((1..bins).map(|k| (lo + k as f64 * w) - delta));
    edges.push(hi + delta);
    edges
}

/// The bin of `v`: `e_k ≤ v < e_{k+1}`, the last bin including its right edge.
pub(crate) fn bin_of(edges: &[f64], v: f64) -> Option<usize> {
    let bins = edges.len() - 1;
    let k = edges.partition_point(|&e| e <= v);
    match k {
        0 => None,
        k if k <= bins => Some(k - 1),
        _ if v == edges[bins] => Some(bins - 1),
        _ => None,
    }
}

/// Counts of the values in each bin.
pub(crate) fn histogram_counts(a: &[f64], edges: &[f64]) -> Vec<usize> {
    let mut counts = vec![0; edges.len() - 1];
    for &v in a {
        if let Some(k) = bin_of(edges, v) {
            counts[k] += 1;
        }
    }
    counts
}

/// Number of histogram bins: the larger of Sturges and Freedman–Diaconis, within `[1, m]`.
pub(crate) fn auto_bins(a: &[f64]) -> usize {
    let m = a.len();
    let s = sorted(a);
    let (lo, hi) = (s[0], s[m - 1]);
    let range = hi - lo;
    let scale = hi.abs().max(lo.abs());
    let sturges = ((m as f64).log2() + 1.0).ceil();
    let iqr = percentile_sorted(&s, 0.75) - percentile_sorted(&s, 0.25);
    let fd = if range > 0.0 && iqr > 1e-12 * scale {
        let h = 2.0 * iqr * (m as f64).powf(-1.0 / 3.0);
        (range / h).ceil()
    } else {
        sturges
    };
    sturges.max(fd).clamp(1.0, m as f64) as usize
}

/// Least-squares line `y = slope·x + intercept`; `(0, 0)` when the abscissae coincide.
pub(crate) fn linear_fit(x: impl Iterator<Item = f64>, y: impl Iterator<Item = f64>) -> (f64, f64) {
    let (mut n, mut sx, mut sxx, mut sxy, mut sy) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for (xi, yi) in x.zip(y) {
        n += 1.0;
        sx += xi;
        sxx += xi * xi;
        sxy += xi * yi;
        sy += yi;
    }
    let d = n * sxx - sx * sx;
    if d == 0.0 {
        return (0.0, 0.0);
    }
    ((n * sxy - sx * sy) / d, (sy * sxx - sx * sxy) / d)
}

/// Symbols 0, 1, 2 for the lower, middle and upper thirds of the values (equiprobable).
pub(crate) fn three_symbols(a: &[f64]) -> Vec<usize> {
    let s = sorted(a);
    let third = 1.0 / 3.0;
    let mut q = [0.0; 4];
    let mut p = 0.0;
    for qk in &mut q {
        *qk = quantile_sorted(&s, p);
        p += third;
    }
    q[0] -= 1.0;
    a.iter()
        .map(|&v| {
            (1..=3)
                .find(|&k| q[k - 1] < v && v <= q[k])
                .map_or(2, |k| k - 1)
        })
        .collect()
}

/// Length of the longest run of `value` in `bits`.
pub(crate) fn longest_run(bits: impl Iterator<Item = bool>, value: bool) -> f64 {
    let (mut best, mut run) = (0_usize, 0_usize);
    for b in bits {
        if b == value {
            run += 1;
            best = best.max(run);
        } else {
            run = 0;
        }
    }
    best as f64
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn median_odd_and_even() {
        assert_eq!(median(&[3.0, 1.0, 2.0]), 2.0);
        assert_eq!(median(&[4.0, 1.0, 3.0, 2.0]), 2.5);
    }

    #[test]
    fn edge_value_goes_to_upper_bin() {
        let a = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0];
        let edges = histogram_edges(&a, 5);
        assert_eq!(bin_of(&edges, 1.0), Some(1));
        assert_eq!(bin_of(&edges, 5.0), Some(4));
        assert_eq!(histogram_counts(&a, &edges), vec![1, 1, 1, 1, 2]);
    }

    #[test]
    fn three_symbols_are_equiprobable() {
        let a: Vec<f64> = (0..9).map(f64::from).collect();
        assert_eq!(three_symbols(&a), vec![0, 0, 0, 1, 1, 1, 2, 2, 2]);
    }

    #[test]
    fn longest_runs() {
        let bits = [true, true, false, true, true, true, false];
        assert_eq!(longest_run(bits.into_iter(), true), 3.0);
        assert_eq!(longest_run(bits.into_iter(), false), 1.0);
    }
}
