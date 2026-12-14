//! Precipitation optics checked against its closed forms. The expected values were computed separately from
//! the code (python's math, 2026-12-14) from the formulas the module's MODEL states: `Λ = 4.1 R^-0.21`,
//! `σ = π N0 / Λ³ · 1e-6`, `T_c = 1 / (1 + 0.75 (1 − g) τ)`, and the direct beam `e^{-τ/μ0}`
//!
//! Author: Moroya Sakamoto

use alice_climate::precipitation_optics::{
    cloud_diffuse, cloud_direct, cloud_is_raining_class, marshall_palmer_slope, rain_extinction,
    rain_kept_along, NIMBOSTRATUS_TAU_MIN, WATER_CLOUD_ASYMMETRY,
};

/// alice-det-math and python's libm each land within a few ulp of the true value. A relative tolerance of 1e-12
/// is far above their difference and far below any error in a formula.
const REL: f64 = 1e-12;

fn close(got: f64, want: f64) -> bool {
    ((got - want) / want).abs() <= REL
}

#[test]
fn marshall_palmer_slope_at_4_and_20_mm_h() {
    assert!(close(marshall_palmer_slope(4.0), 3.064_440_959_701_624));
    assert!(close(marshall_palmer_slope(20.0), 2.185_584_276_565_134_3));
}

#[test]
fn rain_extinction_at_4_and_20_mm_h() {
    // visibility 3.912 / σ ≈ 4.5 km and 1.6 km
    assert!(
        close(rain_extinction(4.0), 8.733_454_944_092_042e-4),
        "{}",
        rain_extinction(4.0)
    );
    assert!(
        close(rain_extinction(20.0), 2.407_338_640_426_624_2e-3),
        "{}",
        rain_extinction(20.0)
    );
}

#[test]
fn no_rain_no_extinction_and_a_ray_keeps_all() {
    assert_eq!(rain_extinction(0.0), 0.0);
    assert_eq!(rain_extinction(-1.0), 0.0);
    assert_eq!(rain_extinction(f64::NAN), 0.0);
    assert_eq!(rain_extinction(f64::INFINITY), 0.0);
    assert_eq!(rain_kept_along(0.0, 100.0), 1.0);
    assert_eq!(rain_kept_along(20.0, 0.0), 1.0);
    assert_eq!(rain_kept_along(20.0, -5.0), 1.0);
}

#[test]
fn heavier_rain_keeps_less_along_the_same_ray() {
    let d = 50.0;
    assert!(rain_kept_along(20.0, d) < rain_kept_along(4.0, d));
    // e^{-σ d} at 50 m, using the σ above
    assert!(close(
        rain_kept_along(20.0, d),
        (-2.407_338_640_426_624_2e-3_f64 * d).exp()
    ));
}

#[test]
fn cloud_diffuse_transmittance_two_stream() {
    let g = WATER_CLOUD_ASYMMETRY;
    assert!(
        close(cloud_diffuse(30.0, g), 0.228_571_428_571_428_56),
        "{}",
        cloud_diffuse(30.0, g)
    );
    assert!(
        close(cloud_diffuse(60.0, g), 0.129_032_258_064_516_15),
        "{}",
        cloud_diffuse(60.0, g)
    );
    assert_eq!(cloud_diffuse(0.0, g), 1.0);
    assert_eq!(cloud_diffuse(-3.0, g), 1.0);
    // a scatterer that only scatters forward (g = 1) lets all the diffuse light through
    assert_eq!(cloud_diffuse(60.0, 1.0), 1.0);
}

#[test]
fn direct_beam_through_the_cloud() {
    assert!(
        close(cloud_direct(30.0, 0.5), 8.756_510_762_696_52e-27),
        "{}",
        cloud_direct(30.0, 0.5)
    );
    assert_eq!(cloud_direct(30.0, 0.0), 0.0);
    assert_eq!(cloud_direct(30.0, -0.3), 0.0);
    assert_eq!(cloud_direct(0.0, 0.7), 1.0);
    // under a raining cloud the direct beam is far weaker than the diffuse light, so shadows disappear
    let tau = NIMBOSTRATUS_TAU_MIN + 1.0;
    assert!(cloud_direct(tau, 1.0) < 1e-6 * cloud_diffuse(tau, WATER_CLOUD_ASYMMETRY));
}

#[test]
fn the_raining_class_edge() {
    assert!(!cloud_is_raining_class(NIMBOSTRATUS_TAU_MIN));
    assert!(cloud_is_raining_class(30.0));
    assert!(!cloud_is_raining_class(5.0));
}
