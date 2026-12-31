# Spectral variance in three-dimensional hierarchical laminates

[Dylan Taylor](https://orcid.org/0009-0002-2407-2482) · Independent Researcher · Denver, Colorado, USA  
**Version 4** · 31 December 2026 · Preprint

[PDF](paper.pdf) · [Offline HTML](paper.html) · [LaTeX](paper.tex) · [Markdown](paper.md) · [Plain text](paper.txt) · [BibTeX](paper.bib) · [Terms](LICENSE.md)

Theorem 13 improves the normalized spectral variance bound for finite three-dimensional hierarchical laminates. Theorem 14 constructs attainable first hits where all commuting continuation trials are strictly suboptimal. Theorem 15 shows that the representation cost of joint observations can grow without bound even at fixed moments.

## Run the checks

Use an unmodified, extracted copy of this directory with Python 3.12. The default run checks the manifest, runs both final scalar programs and the transfer, checks coverage using the fresh logs and compares the two full coefficient tables case by case. It requires only the standard library.

```sh
python3 -B run_checks.py --hashes
python3 -B run_checks.py
```

The full run includes the older bounds, original paths, continuation, physical examples, tensor checks and a supplementary scalar certificate. In an environment with NumPy 2.3.5, run the second command below directly. Use the first command to install the pinned dependency in a virtual environment if necessary.

```sh
python3 -m pip install -r requirements.txt
python3 -B run_checks.py --all
```

Expect **5 programs** for the core run or **31 programs** for the full run. Use `--jobs 1` to run one group at a time. Calculations can take several minutes. The runner works in a temporary copy. It checks outputs against the archived logs, ignoring elapsed times. The floating-point solver is checked by its numerical tests, since the printed iterates can vary. The full run regenerates both classic JSON files, compares them byte for byte, then tests the tensor calculation with the regenerated joint law. SHA256SUMS covers every distributed file except itself. The manifest checks file integrity and does not authenticate the author.

## What the checks cover

| Calculation | Expected result | Location |
| --- | --- | --- |
| Final expansion and interpolation | 17 cases each, 287 and 242 accepted boxes | research |
| Equality before rounding | All 186,990 coefficients coincide | review/compare.py |
| Alternative logarithm bound | 17 cases and 220 boxes, four negative controls | review/additional-check |
| Physical and score comparisons | 162 physical splits and 580 score evaluations | audit |
| Attainable fields | 8 and 10 distinct fields in two laws | research/atg.py |
| Fixed-moment family | Examples through 800 atoms and 12,800 physical leaves | research/replication.py and review/lift.py |

All three scalar calculations rely on the analytic reduction. A separate AI review examined Theorem 13 and the scalar programs. Section 24 describes the AI contributions. The preprint has not undergone human peer review or formal proof verification.

## Reading guide

| Pages | Subject | What to check |
| --- | --- | --- |
| 2–16 | Physical reduction, earlier upper construction and baseline lower bounds | Theorems 1–4 and the scope of the old scalar obstruction |
| 17–26 | Reachable states, visit probabilities and joint laws | Theorems 5–9 and the distinction between individual visits and first hits |
| 27–38 | Local optimization, singular budgets and continuation | Theorems 10–12 |
| 39–43 | Earlier stopping and one-sided adjustment | Theorem 13 and the two independent scalar verifiers |
| 44–48 | Off-diagonal continuation tests | Theorem 14, strict separation and sharp monotone probabilities |
| 49–52 | Arithmetic tensor geometry | Theorem 15 and the finite and asymptotic bounds on representations |
| 53–54 | Conclusions, evidence, attribution and references | Scope of each conclusion |

### The new coefficients

The physical constant is greater than 0.330320853055. The model constant is greater than 0.347004654672 and applies to unrestricted physical trees in the small-shift limit. At positive shifts use the maximum of the physical G bound and the implicit S correction on page 39. The example at X = 10⁻⁷ gives a lower bound greater than 0.332846749846. All digits displayed as lower bounds are truncated.

The earlier stopping comparison gives these improvements. The local advantage at noncommuting hits is a separate result. The ATG theorem constrains representations of the joint first-hit law. It also shows why the two moments by themselves do not control that complexity. The general cost-constrained joint reachability problem and the sharp variance coefficient remain open.

## Individual checks for §§20–22

Keep assertions enabled. Python 3.12 was used for these runs. Run commands within the indicated directory and keep the directory structure intact. The new scalar proofs use only the Python standard library. The adjacent log files record the outputs. Timings can differ.

```sh
cd research
python3 verify.py
python3 audit.py
python3 transfer.py
python3 early.py
python3 oblique.py
python3 surface.py
python3 atg.py
python3 replication.py
python3 crosscheck.py
cd ..
```

- **verify.py** expands the cleared polynomials in exact arithmetic. The common downward scaling and midpoint rounding give one-sided bounds. The second and third indices in each output line start at zero. The array sizes include degree zero. The last pair gives the number of accepted boxes and the maximum recursion depth.
- **audit.py** independently evaluates the diagonal trace expression and interpolates exactly at rational points. It uses integer subdivision with common factors, a different order of axes and no import of the expansion implementation. Both computations rely on the analytic reduction and the same logarithm inequality. The 17 cases require 287 and 242 accepted boxes respectively.
- **transfer.py** compares squared coefficients exactly and encloses the square roots in the finite-shift equation with integer arithmetic. Read each endpoint in units of 10⁻²⁰. **early.py** certifies the intermediate uniform dilation profiles before the final adjustments.
- **oblique.py** and **surface.py** check the four concrete first hits. The shared helper files are algebra.py and instances.py. The scripts verify rational identities, positivity, dual feasibility, trial costs and strict gaps. Probability values printed in decimal are illustrations of the exact formulas in the paper.
- **atg.py** reads the physical stopping laws in classic/joint.json, combines identical fields, checks the masses and recovers all entries of the normalized shared indices. **replication.py** tests the invariant family for six sizes. The all-size statement is proved in the text. The external result used is [OpenAI, Arithmetic tensor geometry, Theorem 1.1 and Corollary 1.2](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf).

When run individually, crosscheck.py reads the saved logs. The runner supplies fresh logs. It checks their coverage and tests the trace identities on actual earlier hits and eight singular examples. It also checks the elementary arithmetic of the finite wire bound.

To run only the final S or G expansion test, pass S or G as a positional argument to verify.py. The independent audit accepts chart names such as T1F or G2. A complete proof uses all the listed cases. The two full scalar runs can take several minutes.

## Reproduce the incorporated work

Run the baseline checks from the classic directory. The scripts reachability.py and joint.py regenerate paths.json and joint.json. The latter records rational masses and fields. Axis labels in the physical data start at one. The independent physical reconstruction uses pure leaves, raw shares and normals.

```sh
cd classic
python3 verify.py
python3 audit.py
python3 limits.py
python3 monotone.py
python3 reachability.py
python3 joint.py
python3 physical.py
python3 occupancy.py
cd ..
```

The continuation directory preserves the checks for Theorem 12 and the local analysis in §15. Its interpolation audit and optional numerical solver require NumPy. The original runs used NumPy 2.3.5. The solver is illustrative. No floating-point optimization output is required as a proof input.

```sh
cd continuation
python3 verify.py
python3 audit.py
python3 gains.py
python3 transfer.py
python3 identities.py
python3 matrix.py
cd ..
```

The continuation audit bounds the absolute size of the initial downward-scaled integers by 2⁶¹. A pair sum has magnitude at most 2⁶². For weighted interpolation the weights sum to 2²⁰. Decomposing coefficients into a signed high part and a nonnegative 20-bit remainder bounds the weighted sums by 2⁶¹ and less than 2⁴⁰ respectively. The uncertain determinant comparisons use unbounded integers. This implementation applies to §18. The final §20 interpolation proof uses unbounded integers throughout.

## Supplementary checks and provenance

From this directory, run the following commands individually if needed.

```sh
python3 -B audit/physical_checks.py
python3 -B audit/challenge.py
python3 -B review/compare.py
python3 -B review/prefix.py
python3 -B review/trials.py
python3 -B review/lift.py
python3 -B review/additional-check/orthant.py
python3 -B review/additional-check/test_orthant.py
```

The first two programs check the inherited interval comparison, staircase weights, angular coefficient, physical splits, transfer values and pointwise diagonal scores. The next four compare the exact coefficient arrays, test the averaging example in §14, verify the four trial gaps and reconstruct the tensor examples from physical leaves. The last two check an alternative rational bound using exact arithmetic. See [method.txt](review/additional-check/method.txt).

The [Version 2 manuscript](https://github.com/DTaylor2027/spectral-variance-laminates/blob/main/spectral-variance-v2-dylan-taylor.md) and [comparison supplement](https://github.com/DTaylor2027/spectral-variance-laminates/blob/main/comparison.md) supply the earlier results used in §§1–4. The branch tables and small-angle derivation of Theorems 1 and 2 were carried forward. The aggregate interval endpoints and angular coefficient were rechecked. Version 3 was a working manuscript. The open question in §23 concerns joint first-hit laws with a cost constraint.

## Rebuild the reading copies

The source of record is [rendering/paper.txt](rendering/paper.txt). The PDF supplies the page numbers in this guide. The following scripts write to this directory. Work on a separate copy to preserve the archived checksums.

```sh
python3 -B rendering/sources.py
python3 -B rendering/typeset.py
python3 -B rendering/web.py
```

The first script exports Markdown, plain text with TeX math and standalone LaTeX. The LaTeX export was checked structurally and was not compiled. It may paginate differently. The second produced the supplied PDF directly with ReportLab 4.4.10 on macOS, using the fonts named in the script. The third creates offline HTML with native MathML. It requires Node.js and KaTeX 0.16.47 available as a module. A path to a local KaTeX ES module can also be passed as the first argument. The PDF, HTML and mathematical checks need no online rendering service.

## Citation

Taylor, Dylan (2026). *Spectral variance in three-dimensional hierarchical laminates*. Version 4, 31 December. Preprint. [Version 4 PDF](https://github.com/DTaylor2027/spectral-variance-laminates/blob/preprint-4/v4/paper.pdf).

Use [CITATION.cff](CITATION.cff), [paper.bib](paper.bib) or [metadata.jsonld](metadata.jsonld). For reproducibility, include the repository commit used. No Version 4 DOI is asserted.
