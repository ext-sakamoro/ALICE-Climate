//! Precipitation optics: what falling rain and the cloud it falls from do to sunlight and moonlight.
//!
//! MODEL
//! - Equations: (1) rain extinction along a ray, from the Marshall-Palmer drop size distribution
//!   `N(D) = N0 e^{-ΛD}`, with `N0 = 8000 m⁻³ mm⁻¹` and `Λ = 4.1 R^-0.21 mm⁻¹` (R in mm/h) (Marshall & Palmer
//!   1948, J. Meteor. 5, 165-166). Each drop is large against the wavelength, so its extinction efficiency is 2
//!   (the extinction paradox, van de Hulst 1957). That gives `σ = 2 · (π/4) ∫ D² N(D) dD = π N0 / Λ³`
//!   (mm² m⁻³, ×1e-6 → m⁻¹), and a ray of length d keeps `e^{-σ d}` (Beer-Lambert) (`rain_extinction`,
//!   `rain_kept_along`). (2) a conservatively scattering cloud layer of optical depth τ: the direct beam at
//!   zenith cosine μ0 keeps `e^{-τ/μ0}` (`cloud_direct`). The diffuse light keeps the two-stream transmittance
//!   `T_c = 1 / (1 + 0.75 (1 − g) τ)` (Bohren 1987, Am. J. Phys. 55, 524) (`cloud_diffuse`).
//! - Units: R mm/h, σ m⁻¹, d m; τ, g and the transmittances are dimensionless.
//! - Conservation: (1) light removed from the ray is not tracked (no in-scattering into the ray). (2) the
//!   cloud absorbs nothing (single-scattering albedo 1): `1 − T_c` of the diffuse light is reflected back up.
//! - Range: R ≥ 0, where R = 0, a negative R or a non-finite R gives σ = 0 (`rain_extinction`). μ0 ≤ 0, a
//!   source below the horizon, gives no direct beam (`cloud_direct`). τ < 0 is read as 0 (`cloud_diffuse`).
//!   The Marshall-Palmer fit was made for rates of about 1-23 mm/h; outside that the law still evaluates,
//!   but no data backs it.
//! - Approximations: grey (no wavelength dependence) in both terms (`rain_extinction`, `cloud_diffuse`); one
//!   plane-parallel cloud layer over the whole sky (`cloud_direct`, `cloud_diffuse`); the rate does not
//!   determine τ: no standard law maps one to the other, so τ is an input from the caller's weather law,
//!   and [`NIMBOSTRATUS_TAU_MIN`] is the lower edge of the ISCCP class of a raining cloud (nimbostratus,
//!   τ > 23, Rossow & Schiffer 1999, Bull. Amer. Meteor. Soc. 80, 2261-2287) for the caller to check its
//!   depths against (`cloud_is_raining_class`).
//! - Determinism: f64 through alice-det-math (`exp64`, `powf64`), the same bits on every machine.
//! - Verification: `tests/precipitation_optics.rs` (σ at 4 and 20 mm/h against the closed form computed apart
//!   from the code, the kept fraction along a ray, T_c at τ = 30 and 60, the direct beam, the ranges, the
//!   raining class).
//! - Tiers: L0 only.
//!
//! Author: Moroya Sakamoto

use alice_det_math::double::{exp64, powf64};

/// Marshall-Palmer's intercept (m⁻³ mm⁻¹)
pub const MP_N0: f64 = 8000.0;
/// Marshall-Palmer's slope at 1 mm/h (mm⁻¹)
pub const MP_LAMBDA_1: f64 = 4.1;
/// The power of the rate in Marshall-Palmer's slope
pub const MP_LAMBDA_POWER: f64 = -0.21;
/// The lower edge of the ISCCP optical depth class of a raining cloud (nimbostratus)
pub const NIMBOSTRATUS_TAU_MIN: f64 = 23.0;
/// The asymmetry parameter of water-droplet clouds in visible light
pub const WATER_CLOUD_ASYMMETRY: f64 = 0.85;

/// Marshall-Palmer's slope Λ (mm⁻¹) at rain rate `r` (mm/h)
#[must_use]
pub fn marshall_palmer_slope(r: f64) -> f64 {
    MP_LAMBDA_1 * powf64(r, MP_LAMBDA_POWER)
}

/// The rain's extinction coefficient (m⁻¹) at rate `r` (mm/h): `π N0 / Λ³`, 0 without rain
#[must_use]
pub fn rain_extinction(r: f64) -> f64 {
    if r <= 0.0 || !r.is_finite() {
        return 0.0;
    }
    let l = marshall_palmer_slope(r);
    core::f64::consts::PI * MP_N0 / (l * l * l) * 1e-6
}

/// The fraction of light a ray of `d` metres keeps through rain of rate `r` (mm/h); a negative length is 0
#[must_use]
pub fn rain_kept_along(r: f64, d: f64) -> f64 {
    exp64(-rain_extinction(r) * d.max(0.0))
}

/// The direct beam's transmittance through a cloud of optical depth `tau` at zenith cosine `mu0`
/// (0 below the horizon)
#[must_use]
pub fn cloud_direct(tau: f64, mu0: f64) -> f64 {
    if mu0 <= 0.0 {
        return 0.0;
    }
    exp64(-tau.max(0.0) / mu0)
}

/// The two-stream diffuse transmittance of a conservatively scattering cloud of optical depth `tau`
/// with asymmetry `g` (use [`WATER_CLOUD_ASYMMETRY`] for a water cloud)
#[must_use]
pub fn cloud_diffuse(tau: f64, g: f64) -> f64 {
    1.0 / (1.0 + 0.75 * (1.0 - g) * tau.max(0.0))
}

/// Whether an optical depth lies in the ISCCP class of a raining cloud
#[must_use]
pub fn cloud_is_raining_class(tau: f64) -> bool {
    tau > NIMBOSTRATUS_TAU_MIN
}
