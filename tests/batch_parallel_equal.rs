//! The batch evaluation gives the same bits with and without the `parallel` feature.
//!
//! The test compares, within one build, the bits of the batch against the queries evaluated one by one in
//! order. It then checks a digest of the bits of the whole batch against a pinned value. CI runs this file in both feature sets
//! (default, and `--no-default-features`), so the same pin holds the two builds to the same bits. The pin
//! detects change only; the physics oracles live in their own test files.
//!
//! Author: Moroya Sakamoto

use alice_climate::atmosphere::{AtmosphericLayer, AtmosphericState};
use alice_climate::model::{
    evaluate_climate, evaluate_climate_batch, ClimateQuery, ClimateResponse,
};
use alice_climate::ocean::OceanState;

fn queries() -> Vec<ClimateQuery> {
    let mut q = Vec::new();
    for i in 0..8u64 {
        for j in 0..8u64 {
            q.push(ClimateQuery {
                latitude: -80.0 + 20.0 * i as f64,
                longitude: -170.0 + 45.0 * j as f64,
                altitude_m: -2_000.0 + 1_500.0 * (i + j) as f64,
                timestamp_ns: (i * 8 + j) * 86_400 * 1_000_000_000 * 11,
            });
        }
    }
    q
}

/// Every value of a response as bits, in a fixed order: each f64 by `to_bits` (so -0.0 and the NaN
/// payloads count), the layer and whether the ocean is there as small integers. The patterns name every
/// field, so a field added to a response does not compile here until it is counted
fn bits(r: &ClimateResponse) -> Vec<u64> {
    let ClimateResponse {
        atmosphere,
        ocean,
        layer,
    } = r;
    let AtmosphericState {
        temperature_c,
        pressure_hpa,
        humidity_pct,
        wind_velocity_ms,
        density_kg_m3,
    } = atmosphere;
    let mut v = vec![
        temperature_c.to_bits(),
        pressure_hpa.to_bits(),
        humidity_pct.to_bits(),
        density_kg_m3.to_bits(),
    ];
    v.extend(wind_velocity_ms.iter().map(|x| x.to_bits()));
    v.push(match layer {
        AtmosphericLayer::Troposphere => 0,
        AtmosphericLayer::Stratosphere => 1,
        AtmosphericLayer::Mesosphere => 2,
        AtmosphericLayer::Thermosphere => 3,
    });
    match ocean {
        None => v.push(0),
        Some(OceanState {
            temperature_c,
            salinity_psu,
            current_velocity_ms,
            pressure_bar,
            density_kg_m3,
        }) => {
            v.push(1);
            v.extend([
                temperature_c.to_bits(),
                salinity_psu.to_bits(),
                pressure_bar.to_bits(),
                density_kg_m3.to_bits(),
            ]);
            v.extend(current_velocity_ms.iter().map(|x| x.to_bits()));
        }
    }
    v
}

/// FNV-1a over the little-endian bytes of every response's bits, one response after another
fn digest(responses: &[ClimateResponse]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for r in responses {
        for word in bits(r) {
            for b in word.to_le_bytes() {
                h ^= u64::from(b);
                h = h.wrapping_mul(0x0100_0000_01b3);
            }
        }
    }
    h
}

/// The digest of the batch below: the same in both feature sets and on every platform, because the
/// model computes its transcendental functions with alice-det-math (CI job `digest` runs this test on
/// Linux, macOS and Windows)
const BATCH_DIGEST: u64 = 0x4f07_2487_f804_fb95;

#[test]
fn the_batch_is_the_queries_in_order() {
    let q = queries();
    let batch = evaluate_climate_batch(&q);
    assert_eq!(batch.len(), q.len());
    for (i, (b, one)) in batch.iter().zip(q.iter().map(evaluate_climate)).enumerate() {
        assert_eq!(bits(b), bits(&one), "query {i}");
    }
}

#[test]
fn the_batch_digest_is_the_same_in_every_feature_set() {
    let batch = evaluate_climate_batch(&queries());
    assert_eq!(batch.len(), 64);
    // some responses have an ocean and some do not, so both arms of `bits` are counted
    assert!(batch.iter().any(|r| r.ocean.is_some()) && batch.iter().any(|r| r.ocean.is_none()));
    let d = digest(&batch);
    assert_eq!(d, BATCH_DIGEST, "batch digest {d:#018x}");
}
