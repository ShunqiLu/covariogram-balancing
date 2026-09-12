# Reproducibility code

Python 3.11 or later is required. The mathematical routines use the Python
standard library. Install the pinned verification dependency from the repository
root, then run the common entry point:

```text
python -m pip install -r code/requirements.txt
python code/run_checks.py
```

This runs 470 checks of exact lattice counts, balancing identities, sharp shell
constants, generating functions, sampling, and finite cryptographic calculations.
The two public NIST input files are read from `data/`. Assertions must be enabled;
the entry point rejects Python's `-O` mode.

To also recompute every archived CSV and JSON result and run the full exact scans:

```text
python code/run_checks.py --full
```

The full calculation compares integer, rational, Boolean, and string values
exactly. Floating-point summary values use relative tolerance `1e-12` and absolute
tolerance `1e-14`. Elapsed time, sampler latency, and measured memory are machine
dependent and are excluded from reference equality checks. The sampler uses the
archived seed `20260802`.

`ehrhart_fswa/` holds the mathematical modules; the other Python modules contain
finite scans, reference comparisons, and verification cases. The entry point
prints results to the terminal and leaves the checked data unchanged. Finite
computations validate the implemented formulas on their stated parameter ranges;
the mathematical proofs appear in the paper and supplementary PDF.

## License

All rights reserved.

© 2026 Shunqi Lu. All rights reserved. See [LICENSE](../LICENSE).
