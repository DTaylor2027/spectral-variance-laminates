# Spectral variance in three-dimensional hierarchical laminates

**Dylan Taylor** · [ORCID](https://orcid.org/0009-0002-2407-2482) · Version 4.1 · 1 January 2027

[PDF](paper.pdf) · [HTML](paper.html) · [Markdown](paper.md) · [LaTeX](paper.tex) · [Plain text](paper.txt) · [BibTeX](paper.bib) · [License](LICENSE.md)

The paper proves a uniform lower bound of **0.330320853055** for the normalized spectral variance ratio of finite physical trees. The model bound **0.347004654672** holds in the small-shift limit for physical laminates. The optimal coefficient remains open. The results on wire length assume the planar results of [OpenAI, *Arithmetic tensor geometry*, pp. 2–3](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf). The spectral variance proof is independent of that preprint.

## Changes since Version 4

The bounds and numbering of the theorems are unchanged. The [original Version 4 release](https://github.com/DTaylor2027/spectral-variance-laminates/releases/tag/preprint-4) is preserved.

| Pages | Evidence |
| --- | --- |
| 2, 6, 60–61 | Theorems 1 and 2 identify the remaining analytic dependence on [4]. Appendix B records the source archive and rerun of both exit sums and the angular checks. |
| 49–54 | Section 22 distinguishes the unconditional construction from the functional and wire-length claims. It quotes Theorem 1.1 and Corollary 1.2 of [6] verbatim on pp. 51–52 and derives the bound with the unit-triangle constants. |
| 57–59 | Appendix A gives immutable program paths and hashes, the counting convention and the number of terminal boxes. |

| Theorem | Scalar coefficients per implementation | Expansion boxes | Interpolation boxes |
| --- | ---: | ---: | ---: |
| 13 | 186,990 | 287 | 242 |
| 12 | 222,920 | 521 | 553 |
| 3 | 186,615 | 312 | 314 |
| 4 | 36,300 | 218 | 218 |
| Total | 632,825 | 1,338 | 1,327 |

Entries are counted before subdivision, with shared vertex data counted once per endpoint in Theorem 12. Only Theorem 13 has a full entrywise comparison of the two unrounded tables. A separate calculation with another logarithm bound uses 347,868 entries and 220 boxes. It is excluded from the totals.

## Reproduce the computations

Use the **Spectral-variance-v4.1-release.zip** package. The ZIP contains the paper and source, the complete pinned Version 4 directory, the original Version 2 replication archive, the new runner and its logs. From the extracted package root, use Python 3.12 with assertions enabled.

```sh
python3 -B verify_revision.py
```

This command uses the standard library to verify the Version 4 manifest, the Version 2 archive and its internal manifest. It recounts certificates from stored outputs. For a full replay, use a clean Python environment and run the following commands in the same directory.

```sh
python3 -m pip install -r requirements.txt
python3 -B verify_revision.py --all --jobs 4
```

The complete replay runs the Version 2 construction suite and all 31 Version 4 programs. A successful run ends with `PASS full replay`. See `full.log` for the recorded run. Timings and program completion order may differ. On macOS or Linux with Perl installed, `shasum -a 256 -c SHA256SUMS` checks every file in the extracted package against the root manifest.

### Source editions

The archive contains the canonical manuscript in `v4.1/rendering/paper.txt`. From that directory, `python3 -B sources.py` exports the LaTeX, Markdown and text versions. The PDF is rendered directly by `python3 -B typeset.py` on macOS using ReportLab 4.4.10 and the system fonts specified in the script. The separate LaTeX export may paginate differently. For the standalone HTML edition, run `python3 -B web.py /absolute/path/to/katex.mjs` using Node.js and KaTeX 0.16.47. Fonts, Node.js and Python packages are not redistributed.

### Fixed inputs

- [Version 4 programs and historical manuscript](https://github.com/DTaylor2027/spectral-variance-laminates/tree/35110387727e822bb618028888ced1472888b507/v4)
- [Version 2 text and supplements](https://github.com/DTaylor2027/spectral-variance-laminates/tree/0473a624e01a7212847c573628212e6ff76af7fb)
- [Version 2 replication asset](https://github.com/DTaylor2027/spectral-variance-laminates/releases/download/v2/spectral-variance-v2-replication.tar.gz)

The attachment in the last link is fixed separately by its SHA-256 digest. It is not part of the Git tree. The current paper records these identifiers in Appendices A and B.
