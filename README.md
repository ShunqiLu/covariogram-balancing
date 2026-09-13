# Exact Coordinate-Balancing Calculus and Sharp Stability for Symmetric Lattice Cross-Covariograms

This repository contains the preprint PDF and reproducibility materials for
coordinate balancing for symmetric lattice cross-covariograms, equality certificates, and sharp quantitative stability.

## Paper

[Paper page and abstract](https://shunqilu.github.io/publications/covariogram-balancing.html) · [Direct PDF](https://shunqilu.github.io/publications/covariogram-balancing.pdf).

- [Preprint PDF](paper/covariogram-balancing.pdf).
- [Supplementary appendix PDF](paper/online_resource_crypto.pdf).

Archived preprint: [DOI 10.5281/zenodo.22178367](https://doi.org/10.5281/zenodo.22178367).

## Repository structure

| Location | Contents |
| --- | --- |
| [paper/](paper/) | Preprint and supplementary appendix PDFs. |
| [code/](code/README.md) | Mathematical verification programs, dependencies, and instructions. |
| [data/](data/README.md) | Required inputs and reference numerical results. |
| [CITATION.cff](CITATION.cff) | Machine-readable author and citation metadata. |
| [LICENSE](LICENSE) | License and copyright notice. |
| [manifest.json](manifest.json) | File inventory, sizes, and SHA-256 digests. |
| [SHA256SUMS.txt](SHA256SUMS.txt) | SHA-256 checksums for this public snapshot. |

## Reproduce the checks

Install the dependencies listed in [code/README.md](code/README.md), then run from the repository root:

```text
python code/run_checks.py
```

See [verification instructions](code/README.md) for installation, optional
modes, expected results, and runtime. [Data notes](data/README.md) describe
the inputs and reference outputs.

## Scope of the checks

The programs verify exact counting identities, finite parameter scans, sampling bounds, and archived numerical data. These finite checks supplement the general proofs in the paper and appendix.

The mathematical proofs are contained in the PDFs. This preprint has not
undergone journal peer review.

## Citation

Please cite the article using [CITATION.cff](CITATION.cff).

## License

**All rights reserved**

© 2026 Shunqi Lu. All rights reserved.

See [LICENSE](LICENSE).

## Author

Shunqi Lu, School of Artificial Intelligence, Capital University of Economics
and Business, Beijing 100070, China.

- ORCID: https://orcid.org/0009-0005-8251-2070
- Correspondence: 32023210246@cueb.edu.cn
