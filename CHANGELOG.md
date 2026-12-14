# Changelog

All notable changes to ALICE-Climate will be documented in this file.

## [Unreleased]

### Added
- `precipitation_optics`: rain extinction from the Marshall-Palmer drop sizes (`rain_extinction`, `rain_kept_along`), a cloud's direct beam (`cloud_direct`) and two-stream diffuse transmittance (`cloud_diffuse`), the ISCCP raining class edge, with a MODEL section and closed-form tests (`tests/precipitation_optics.rs`)
- `tests/batch_parallel_equal.rs`: the batch evaluation equals the queries in order, with one digest in both feature sets
- CI: clippy and tests without default features, and a wasm32-unknown-unknown build of the library

### Changed
- `rayon` is optional behind the `parallel` feature (default on); without it the batch is evaluated in order
- `alice-det-math` (git, main) is a dependency for the transcendentals of the precipitation optics

## [0.1.1] - 2026-03-04

### Added
- `ffi` — 17 `al_clm_*` extern "C" functions (Atmosphere 5, Ocean 6, Model 3, Station 2, Utility 1)
- `ffi` — 7 `#[repr(C)]` structs: `FfiAtmosphericState`, `FfiOceanState`, `FfiClimateQuery`, `FfiClimateResponse`, `FfiClimateAnomaly`, `FfiWeatherStation`, `FfiObservation`
- `ffi` — 16 FFI tests (lifecycle, null safety, batch, anomaly)
- `bindings/unity/AliceClimate.cs` — 17 DllImport + 7 structs
- `bindings/ue5/AliceClimate.h` — 17 extern C + 7 structs
- `Cargo.toml` — `crate-type = ["rlib", "staticlib", "cdylib"]`, `ffi` feature
- `README.md`

### Changed
- Total tests: 95 → 111

## [0.1.0] - 2026-02-23

### Added
- `atmosphere` — continuous atmospheric SDF fields (temperature, wind, pressure, humidity)
- `AtmosphericLayer` enum and `standard_atmosphere` model
- `ocean` — ocean layer model (temperature, salinity, currents, pressure, density)
- `OceanLayer` enum with thermocline / halocline profiles
- `model` — unified `ClimateQuery` / `ClimateResponse` with `evaluate_climate` and batch evaluation
- `detect_anomaly` — climate anomaly detection (`AnomalyKind` enum)
- `station` — `WeatherStation` / `Observation` data structures with `StationId`
- 95 tests (94 unit + 1 doc-test)
