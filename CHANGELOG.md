# Changelog

All notable changes to ALICE-Climate will be documented in this file.

## [Unreleased]

### Added
- `precipitation_optics`: rain extinction from the Marshall-Palmer drop sizes (`rain_extinction`, `rain_kept_along`), a cloud's direct beam (`cloud_direct`) and two-stream diffuse transmittance (`cloud_diffuse`), the ISCCP raining class edge, with a MODEL section and closed-form tests (`tests/precipitation_optics.rs`)
- `tests/batch_parallel_equal.rs`: the batch evaluation equals the queries in order, with one digest in both feature sets
- CI: clippy and tests without default features, and a wasm32-unknown-unknown build of the library
- CI: the batch digest and the precipitation optics' digest over a grid of rain rates, path lengths, optical depths and zenith cosines are compared to their pins on Linux, macOS and Windows, in both feature sets (job `digest`, 4 comparisons)
- `station`: a test that antipodal points are πR apart (the haversine term can round above 1 there)
- `scripts/no_libm_check.py`: refuses platform-libm calls (`.sin()` `.cos()` `.exp()` `.powf()` `.sqrt()` ..., and the path form `f64::cos(x)`) in the production code of `src/`, skipping only the `#[cfg(test)]` item, with its own test (CI job `fmt`)

### Changed
- `rayon` is optional behind the `parallel` feature (default on); without it the batch is evaluated in order
- every transcendental function of the library (atmosphere, ocean, solar, station, coupling, model, precipitation optics; 44 calls) is computed with `alice-det-math` instead of the platform's libm, so a query gives the same bits on every platform; the physics tests' errors are unchanged except the pole-to-equator distance (10.456601989715637 km -> 10.456601989713818 km from 10018 km, tolerance 30 km)
- the wasm32 target is declared in `rust-toolchain.toml`

### Fixed
- `WeatherStation::distance_to`: the haversine term is clamped to [0, 1] and square roots use `alice-det-math`'s `sqrt64`; near-antipodal points gave NaN (the term rounded to 1 + 2^-52)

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
