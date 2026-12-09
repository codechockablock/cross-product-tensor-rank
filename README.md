# The tensor rank of the seven-dimensional cross product, and of octonion multiplication

Two preprints, the certificates and verifiers behind every computer-assisted statement in them, and a day-by-day journal of how the work was done.

| Paper | DOI | PDF |
|---|---|---|
| The tensor rank of the seven-dimensional cross product | [10.5281/zenodo.24992040](https://doi.org/10.5281/zenodo.24992040) | [papers/](papers/Hopkins-tensor-rank-seven-dimensional-cross-product.pdf) |
| The octonion threshold and the complex border rank of octonion multiplication | [10.5281/zenodo.24992214](https://doi.org/10.5281/zenodo.24992214) | [papers/](papers/Hopkins-octonion-threshold-border-rank.pdf) |

## Results

The cross product u × v = Im(uv) on the imaginary octonions exists only in dimensions 3 and 7. Its tensor rank is the fewest multiplications any bilinear algorithm for it needs.

Proved:

- **15 ≤ R(×₇) ≤ 18** over ℝ. The upper bound is an explicit 18-term decomposition with rational entries; the previous best, inherited from octonion multiplication, was 24.
- The split real form of the same complex tensor has rank at most 17, so **R_ℂ(×₇) ≤ 17**.
- The complex border rank of ×₇ is exactly **14**. Over ℝ its border rank is at most 17, and that of the split form at most 15.
- For octonion multiplication, **16 ≤ complex border rank ≤ 18**, so border rank cannot prove R(𝕆) ≥ 19.
- Three copies of the quaternion tensor sharing a factor have rank at most 20, not 21.

Numerical only (evidence, not proof): no real decomposition of ×₇ with bounded factors was found at rank 16 or 17, so R(×₇) = 18 is plausible. Proving it remains open.

## Checking the results

Every Python verifier uses only the standard library. It rebuilds the tensor from its definition, reads a certificate and prints a line starting with `RESULT` or `VERIFIED`. To run all ten and check all file checksums:

```sh
./run_verifiers.sh
```

This takes about ten seconds and was tested with Python 3.9. The two lower bounds on border rank are checked in SageMath; the commands are in [verifiers/paperA-cross7/README.md](verifiers/paperA-cross7/README.md) and [verifiers/paperB-octonions/README.md](verifiers/paperB-octonions/README.md), with one table per paper listing each statement, its folder and its command.

## Contents

- `papers/`: the two PDFs and their LaTeX source (`papers/latex/`, compiles with pdfLaTeX).
- `verifiers/`: certificates and verifiers, one folder per paper. These are the same files as the ancillary files in the Zenodo records.
- `journal/journal.md`: a research journal, written from the project's notes, that follows the work day by day from 29 November to 8 December 2026, including the dead ends and the corrections.

## Use of AI

The research was done by the author working with Claude (Anthropic; Claude Opus 5.5 and Claude Fable 5.2). Claude wrote the code, ran the searches, found the decompositions, and drafted the proofs and the text; the author directed the work and is responsible for its content. Every statement labelled as a theorem or proposition rests on a proof in the text or on an exact certificate that a verifier here checks. The papers' "Use of AI" sections and the journal give the details.

## Citing

See [CITATION.cff](CITATION.cff), or cite the Zenodo DOIs above.

## Licence

The code in `verifiers/` and `run_verifiers.sh` is under the MIT licence ([LICENSE](LICENSE)). The papers, the figures, the certificates and the journal are under [Creative Commons Attribution 4.0](https://creativecommons.org/licenses/by/4.0/).
