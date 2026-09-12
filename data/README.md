# Reproducibility data

The CSV and JSON files contain the inputs and numerical reference values used by
`python code/run_checks.py --full`. All paths below are relative to this directory.

| Files | Contents |
|---|---|
| `baseline.csv` | Exact lattice counts and worst-shift acceptance comparisons |
| `common_core.csv`, `common_core_sensitivity.csv` | Common-core parameter choices and acceptance sensitivity |
| `distribution_distance.csv` | Exact output-distribution distances |
| `sampler_benchmark.csv` | Lattice sizes, sampling parameters, and archived timing observations |
| `mldsa_case.csv`, `mldsa_fiber.csv` | Finite ML-DSA parameter and fiber calculations |
| `mldsa_acvp_key_audit.csv` | Public-rank results for 75 official ML-DSA key-generation test vectors |
| `block_asymptotic.csv` | Fixed-block acceptance and asymptotic calculations |
| `performance.csv` | Exact result fingerprints and archived runtime measurements |
| `cross_arbitrary.json` | Exact arbitrary-shift generating-function coefficients |
| `polytope_transfer_phase_scan.json` | Exact transfer increments for finite lattice-body families |
| `structural_threshold_scan.json` | Exact kernel, edge-law, endpoint, and threshold checks |
| `nist-acvp-mldsa-keygen-prompt.json`, `nist-acvp-mldsa-keygen-expected.json` | Official NIST ACVP input and expected key-generation vectors |

The NIST inputs are preserved byte for byte from the public
[NIST ACVP Server ML-DSA test vectors](https://github.com/usnistgov/ACVP-Server/tree/master/gen-val/json-files/ML-DSA-keyGen-FIPS204).
Their `sk` fields are published test-vector values. The verification module checks
the input file hashes before using the vectors.

Integer and rational reference fields are exact. Floating-point fields summarize
those values where applicable. Benchmark time and memory depend on the machine;
they are retained as reference observations and are excluded from equality
checks. The full entry point prints all comparison results without overwriting
these files.
