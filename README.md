# Discovery depth of integer sequences: finite-data calibration

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24582602.svg)](https://doi.org/10.5281/zenodo.24582602)

This archive reproduces the finite-data calibration reported in the manuscript *Discovery Depth of Integer Sequences* by Madjid Mirzavaziri and Daniel Yaqubi.
It contains eight selected sequences, their first 35 terms (internally indexed from n=0), the exact-rational Python implementation, machine-readable results, recurrence witnesses, transform-validation checks, and run metadata.

## Reproduce the reported computation

Requires Python 3.10 or later. No third-party packages are required.

From this directory run:

```bash
python code/reproduce_calibration.py --mode self-test --N 35 --budget 3 --out reproduced
```

The program checks all seven transform/inverse pairs on a rational test prefix, checks three combinatorial identities, and recomputes the finite-data depths. The result files are written to `reproduced/`.

## Exact computational convention

For each candidate recurrence order r=0,...,4 and polynomial degree d=0,...,4, the program uses all N-r available equations and (r+1)(d+1) unknown coefficients. It only tests systems with at least five more equations than unknowns. The final rank/kernel decisions are made exactly over Q. The search explores all 14 operators in T_1 with unit costs and total cost at most 3.

With N=35 and (r,d)=(4,4), there are 31 equations and 25 unknowns, so the excess is six equations. For lower recurrence orders, the implementation uses the additional terminal equations available for that order; it does not truncate every candidate system to the number of equations for order 4.

The script also has `collect` and `analyze` modes, which download a sample from the OEIS and run the same search on it. They need network access and were not used to produce the results in this archive.

## Sequence conventions and sources

See `data/sequence_sources.json` for the definition and indexing of every input.

The OEIS sequences are A000166 (derangements), A000041 (partitions), A000110 (Bell numbers), and the positive-index terms of A001187 (connected labelled graphs). For the graph sequence, the computation sets c_0=0, as required for the connected-class exponential generating function. OEIS A001187 has a(0)=1 under the convention that counts the empty graph; its terms for n>=1 agree with c_n. A001349 is not used: it counts connected unlabelled graphs.

The unit-step sequence u=(0,1,1,...) and the three sequences 2^{k binom(n,2)} for k=1,2,3 are included as examples from the manuscript, not as OEIS downloads.

## Interpretation and limitations

The output is D_35 under the stated finite bounds; it is not a proof of the exact infinite-sequence depth. In particular, the returned value 2 for connected labelled graphs agrees with Conjecture 6.3 but does not prove it. This is a calibration of the implementation on selected examples already discussed in the paper. It is not an independent statistical study of the predictive power of discovery depth, and it does not estimate a correlation with an external measure of discovery time.

The sequence terms are generated from the definitions/recurrences in the source code and recorded in `data/calibration_sequences.json`; the archive does not claim to have downloaded a broad OEIS sample.

## License

The code is released under the MIT License (see `LICENSE`). The data and result files are released under the Creative Commons Attribution 4.0 International License (CC BY 4.0).

## Citation

If you use this archive, please cite it through its Zenodo DOI, [10.5281/zenodo.24582602](https://doi.org/10.5281/zenodo.24582602) and the accompanying paper.
