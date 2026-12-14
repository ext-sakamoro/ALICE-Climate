//! The batch evaluation gives the same bits with and without the `parallel` feature.
//!
//! The test compares, within one build, the batch against the queries evaluated one by one in order. It then
//! checks a digest of the whole batch against a pinned value. CI runs this file in both feature sets
//! (default, and `--no-default-features`), so the same pin holds the two builds to the same bits. The pin
//! detects change only; the physics oracles live in their own test files.
//!
//! Author: Moroya Sakamoto

use alice_climate::model::{evaluate_climate, evaluate_climate_batch, ClimateQuery};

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

/// FNV-1a over the exact (round-trip) text of every response: `{:?}` of f64 prints its shortest
/// round-trip decimal, so equal text means equal bits
fn digest(texts: &[String]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for t in texts {
        for b in t.bytes().chain(std::iter::once(0)) {
            h ^= u64::from(b);
            h = h.wrapping_mul(0x0100_0000_01b3);
        }
    }
    h
}

/// The digest of the batch below, the same in both feature sets
const BATCH_DIGEST: u64 = 0x4ad8_2c81_c2b0_e12e;

#[test]
fn the_batch_is_the_queries_in_order() {
    let q = queries();
    let batch = evaluate_climate_batch(&q);
    assert_eq!(batch.len(), q.len());
    for (i, (b, one)) in batch.iter().zip(q.iter().map(evaluate_climate)).enumerate() {
        assert_eq!(format!("{b:?}"), format!("{one:?}"), "query {i}");
    }
}

#[test]
fn the_batch_digest_is_the_same_in_every_feature_set() {
    let texts: Vec<String> = evaluate_climate_batch(&queries())
        .iter()
        .map(|r| format!("{r:?}"))
        .collect();
    assert_eq!(texts.len(), 64);
    let d = digest(&texts);
    assert_eq!(d, BATCH_DIGEST, "batch digest {d:#018x}");
}
