# Spectral variance in three-dimensional hierarchical laminates

**Dylan Taylor** · [ORCID 0009-0002-2407-2482](https://orcid.org/0009-0002-2407-2482) · Version 4.1 · 1 January 2027

[Read the revised paper](v4.1/paper.pdf) · [Verification guide](v4.1/) · [Complete release](https://github.com/DTaylor2027/spectral-variance-laminates/releases/tag/preprint-4.1) · [Citation](v4.1/paper.bib) · [Terms](v4.1/LICENSE.md)

Version 4.1 preserves the bounds of **0.330320853055** for finite physical trees and **0.347004654672** in the model and physical small-shift limit. Appendices A and B identify the certificate programs and document the construction reruns. Section 22 quotes the two external results used for the conditional wire-length estimates. The variance bounds are independent of those results.

**[Download the Version 4.1 replication dataset (ZIP)](https://raw.githubusercontent.com/DTaylor2027/spectral-variance-laminates/main/data/v4.1/spectral-variance-v4.1-replication.zip)** · [Browse tables, documentation and checksums](data/v4.1/) · [Cite the dataset](data/v4.1/CITATION.cff)

The standalone CC0 dataset includes the construction inputs, path and joint-law records, verification programs, reference logs and four CSV tables. The [Version 2 dataset](https://github.com/DTaylor2027/spectral-variance-laminates/releases/download/v2/spectral-variance-v2-replication.tar.gz) remains available separately.

## Version 4 archive

**Dylan Taylor** · [ORCID 0009-0002-2407-2482](https://orcid.org/0009-0002-2407-2482) · Version 4 · 31 December 2026

[Read the Version 4 preprint (PDF)](v4/paper.pdf) · [Source and verification guide](v4/) · [Citation](v4/paper.bib) · [Terms](v4/LICENSE.md)

Version 4 improves the uniform lower bound on the normalized spectral variance ratio to 0.330320853055 for finite three-dimensional hierarchical laminates. In the model and in the small-shift limit for physical laminates, the coefficient exceeds 0.347004654672. The paper also characterizes reachable states, analyzes continuation costs and applies arithmetic tensor geometry to joint observations at first hits. The sharp variance coefficient remains open.

The original Version 4 manuscript text is licensed under CC BY 4.0. The author dedicates the new replication material to the public domain under CC0 as detailed in the [Version 4 terms](v4/LICENSE.md). See §24 for the scope of verification and AI assistance.

## Version 2 archive

**Dylan Taylor** · Independent Researcher · Denver, Colorado, USA  
[ORCID 0009-0002-2407-2482](https://orcid.org/0009-0002-2407-2482) · Version 2 · 23 December 2026

[Read the paper (PDF)](spectral-variance-v2-dylan-taylor.pdf) · [Offline HTML](spectral-variance-v2-dylan-taylor.html) · [Markdown](spectral-variance-v2-dylan-taylor.md) · [LaTeX](spectral-variance-v2-dylan-taylor.tex)

How small can the spectral variance be at a prescribed mean? In a three-dimensional hierarchy of layers, two successive choices of an oblique normal give a ratio below the limiting staircase value. A separate construction beats the same benchmark even if every normal must be arbitrarily close to an axis of a fixed frame. Both constructions cover every prescribed shift in the interval 0 < δ ≤ (1 − f)/12.

The paper also gives lower bounds for arbitrary normals. The coefficient is √(40/369) at every positive shift. The lower limit of the ratio as the shift tends to zero is at least √(500000/4229361). The sharp constants and optimality of the staircase for exactly fixed axes remain open.

## Reading the proof

| Question | Where to look |
| --- | --- |
| How is the ratio defined, and which hypotheses apply? | Results and §1 |
| Which construction beats the staircase? | §§2–4 and Theorem 1 |
| What if the allowed rotations are very small? | §5 and Theorem 2 |
| Why are the lower bounds independent of depth? | §§6–10 and the [standalone split lemma](split-lemma.md) |
| Which comparisons are known to be limited? | §11 and the [earlier estimates in reference 4](comparison.md) |
| How far do these results extend? | §12 and Supplements A–C |

Download the HTML files and open them locally for offline reading with native MathML. The [split proof](split-lemma.html) and [comparison supplement](comparison.html) are self-contained reading copies. The PDF was typeset from the HTML. The LaTeX file provides a separate editable source. Run pdfLaTeX twice to resolve internal links.

## Version 2 data and reproducibility

The Harvard Dataverse identifier [10.7910/DVN/GMCAUS](https://doi.org/10.7910/DVN/GMCAUS) is reserved for the replication dataset. Use the Version 2 archive named `spectral-variance-v2-replication.tar.gz` and its accompanying README. From the extracted directory, install the pinned requirements and run `python3 -B run_all.py` with a C++17 compiler available. The archive includes construction parameters, certificates, background checks, the fixed-frame grid verifier, and recorded results. The checks rely on the mathematical reductions in the paper.

[SHA256SUMS.txt](SHA256SUMS.txt) identifies the paper files in this edition. The earlier 21-row table, figure and scripts in the December 21 repository history are superseded. Use the archive above for the results of this revision.

## Citation and credit

Taylor, Dylan (2026). *Spectral variance in three-dimensional hierarchical laminates*. Version 2. Preprint. [BibTeX](CITATION.bib) · [Data citation](CITATION-DATA.bib)

This revises the [anonymous first version on AIRR](https://airr.science/papers/ARR-2026-2QKMHWYAZA9Q0SQG/versions/v1/). Dylan Taylor directed the research. AI assistance was extensive throughout the work. The [contribution statement](CONTRIBUTIONS.txt) identifies the tools and the scope of checking.

Original Version 2 text is licensed under CC BY 4.0. The replication package and material previously released under CC0 remain CC0. See the [license](LICENSE.md).
