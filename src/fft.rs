//! Discrete Fourier transform, autocorrelation and power spectrum.

use std::f64::consts::PI;

#[derive(Clone, Copy, Debug)]
struct Complex {
    re: f64,
    im: f64,
}

impl Complex {
    const ZERO: Self = Self { re: 0.0, im: 0.0 };

    fn mul(self, o: Self) -> Self {
        Self {
            re: self.re * o.re - self.im * o.im,
            im: self.re * o.im + self.im * o.re,
        }
    }
}

/// In-place radix-2 decimation-in-time DFT, `X_k = Σ u_j·exp(−2πi·jk/N)`; `N` a power of two.
fn dft(a: &mut [Complex]) {
    let n = a.len();
    debug_assert!(n.is_power_of_two());
    let bits = n.trailing_zeros();
    if bits == 0 {
        return;
    }
    for i in 0..n {
        let j = i.reverse_bits() >> (usize::BITS - bits);
        if i < j {
            a.swap(i, j);
        }
    }
    // exp(−2πi·m/N) for m < N/2.
    let twiddles: Vec<Complex> = (0..n / 2)
        .map(|m| {
            let angle = -(2.0 * PI * m as f64) / n as f64;
            Complex {
                re: angle.cos(),
                im: angle.sin(),
            }
        })
        .collect();
    let mut half = 1;
    while half < n {
        let step = n / (2 * half);
        for start in (0..n).step_by(2 * half) {
            for k in 0..half {
                let t = a[start + k + half].mul(twiddles[k * step]);
                let u = a[start + k];
                a[start + k] = Complex {
                    re: u.re + t.re,
                    im: u.im + t.im,
                };
                a[start + k + half] = Complex {
                    re: u.re - t.re,
                    im: u.im - t.im,
                };
            }
        }
        half *= 2;
    }
}

/// `Σ_j v_j·v_{j+k}` for every lag `k`, as `N` times complex values (`N` the transform length),
/// computed with the zero-padded transform.
fn lag_products(v: &[f64]) -> Vec<Complex> {
    let n = 2 * v.len().next_power_of_two();
    let mut a = vec![Complex::ZERO; n];
    for (aj, vj) in a.iter_mut().zip(v) {
        aj.re = *vj;
    }
    dft(&mut a);
    for ak in &mut a {
        *ak = ak.mul(Complex {
            re: ak.re,
            im: -ak.im,
        });
    }
    // The forward transform again: N times the inverse, as the power spectrum is real and even.
    dft(&mut a);
    a
}

/// Autocorrelation at lags `0 … m − 1`, normalized so that lag 0 is 1 (biased: no `1/(m − k)`).
/// All NaN for a constant series.
pub(crate) fn autocorrelation(u: &[f64]) -> Vec<f64> {
    let mean = crate::stats::mean(u);
    let v: Vec<f64> = u.iter().map(|x| x - mean).collect();
    let g = lag_products(&v);
    let g0 = g[0];
    let denom = g0.re * g0.re + g0.im * g0.im;
    g[..u.len()]
        .iter()
        .map(|g| (g.re * g0.re + g.im * g0.im) / denom)
        .collect()
}

/// `Σ_j u_j·u_{j+k}` for lags `0 … m − 1`, without removing the mean.
pub(crate) fn lag_sums(u: &[f64]) -> Vec<f64> {
    let g = lag_products(u);
    let n = g.len() as f64;
    g[..u.len()].iter().map(|g| g.re / n).collect()
}

/// One-sided power spectrum of `z` zero-padded to the next power of two `N`: the bins `1 … N/2`
/// (DC dropped, Nyquist kept, all doubled), floored at `1e-12` of the maximum, with their
/// angular frequencies `2π·k/N`. Empty for one sample.
pub(crate) fn power_spectrum(z: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let n = z.len().next_power_of_two();
    let mut a = vec![Complex::ZERO; n];
    for (ak, zk) in a.iter_mut().zip(z) {
        ak.re = *zk;
    }
    dft(&mut a);
    let len = z.len() as f64;
    let mut power: Vec<f64> = a[1..=n / 2]
        .iter()
        .map(|c| {
            let abs = c.re.hypot(c.im);
            (2.0 * abs) * abs / len / (2.0 * PI)
        })
        .collect();
    let floor = 1e-12 * power.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    for p in &mut power {
        if *p < floor {
            *p = floor;
        }
    }
    let freq = (1..=n / 2)
        .map(|k| (2.0 * PI * k as f64) / n as f64)
        .collect();
    (power, freq)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn autocorrelation_matches_direct_sum() {
        let u = [1.0, 3.0, -2.0, 0.5, 4.0, -1.0, 2.0];
        let mean = u.iter().sum::<f64>() / u.len() as f64;
        let v: Vec<f64> = u.iter().map(|x| x - mean).collect();
        let r0: f64 = v.iter().map(|x| x * x).sum();
        let r = autocorrelation(&u);
        for (k, rk) in r.iter().enumerate() {
            let direct: f64 = (0..u.len() - k).map(|j| v[j] * v[j + k]).sum::<f64>() / r0;
            assert!((rk - direct).abs() < 1e-12, "lag {k}: {rk} vs {direct}");
        }
    }

    #[test]
    fn lag_sums_match_direct_sum() {
        let u = [1.0, 3.0, -2.0, 0.5, 4.0, -1.0, 2.0];
        for (k, s) in lag_sums(&u).iter().enumerate() {
            let direct: f64 = (0..u.len() - k).map(|j| u[j] * u[j + k]).sum();
            assert!((s - direct).abs() < 1e-12, "lag {k}: {s} vs {direct}");
        }
    }

    #[test]
    fn spectrum_of_a_cosine_peaks_at_its_frequency() {
        let z: Vec<f64> = (0..64)
            .map(|i| (2.0 * PI * 8.0 * f64::from(i) / 64.0).cos())
            .collect();
        let (power, freq) = power_spectrum(&z);
        let peak = (0..power.len())
            .max_by(|&a, &b| power[a].total_cmp(&power[b]))
            .unwrap_or_default();
        assert!((freq[peak] - 2.0 * PI * 8.0 / 64.0).abs() < 1e-12);
    }
}
