# Spectral variance in three-dimensional hierarchical laminates

**Dylan Taylor** · Independent Researcher · Denver, Colorado, USA  
[ORCID 0009-0002-2407-2482](https://orcid.org/0009-0002-2407-2482) · Preprint draft · Version 2 · 21 December 2026

[Manuscript](spectral-variance-v2-dylan-taylor.html) · [LaTeX source](spectral-variance-v2-dylan-taylor.tex) · [Computed table](tree_moments.csv) · [Contributions and AI use](CONTRIBUTIONS.txt)

How small can the spectral variance of a three-dimensional hierarchical laminate be when its spectral mean is prescribed? Section 3 gives a lower bound for arbitrary layer normals. Section 7 obtains an optimum for a restricted coating class. Section 8 gives a counterexample outside that class and a family approaching a smaller value. The unrestricted sharp constant remains open.

Download the HTML manuscript and open it in a browser with MathML support. It includes the equations, figure and two verification programs for offline reading. The [PDF](variance-bounds.pdf) contains Figure 1 only. The [AIRR record for version 1](https://airr.science/papers/ARR-2026-2QKMHWYAZA9Q0SQG/versions/v1/) contains the earlier screening reports. The new arguments have not undergone independent peer review.

## Replication data and reuse

Taylor, Dylan (2026). *Replication data for Spectral variance in three-dimensional hierarchical laminates*. Harvard Dataverse. [Dataset DOI 10.7910/DVN/GMCAUS](https://doi.org/10.7910/DVN/GMCAUS).

| Material | Terms |
| --- | --- |
| Original material in the version 2 paper, LaTeX source and Figure 1 | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |
| Entire replication package, including the scripts, embedded Python listings, table, logs and documentation | [CC0 1.0 Universal](https://creativecommons.org/publicdomain/zero/1.0/) |

The DOI identifies the dataset. Use the preprint citation for the mathematical results. See [reuse and attribution](LICENSE.md) for the status of earlier CC0 material and a suggested credit line.

## Reproduce the calculations

Use Python 3.12 with assertions enabled. From the repository root, run the following in a fresh virtual environment.

```sh
python3 -m pip install -r requirements.txt
python3 reproduce.py
```

The second command runs the three programs in a temporary directory. It compares the regenerated 21-row table and the two verification logs against the archived results. It leaves the originals unchanged. The checks cover finite examples, identities and sign conditions. The proofs for arbitrary trees and the limiting family are in the manuscript.

| Program | What it checks |
| --- | --- |
| [make_table.py](make_table.py) | Reconstructs the finite trees for Section 8 and compares the results with closed formulas. Running it directly rewrites the CSV. |
| [check_endpoint.py](check_endpoint.py) | Evaluates the trees with rational arithmetic and checks rotations, phase fractions and outer coatings. Use argument `22` for the archived run. |
| [verify_laminates_v2.py](verify_laminates_v2.py) | Uses SymPy to check symbolic identities, inequalities and polynomial signs. |

The table and finite-tree programs use only the Python standard library. The [recorded output](verification.txt) lists the symbolic checks first, followed by the tree checks.

## Read the data

Read the fractions in [tree_moments.csv](tree_moments.csv) as text to avoid automatic date conversion. The 21 rows represent calculated examples at equal phase fractions. All quantities are dimensionless.

| Field | Meaning |
| --- | --- |
| `n` | Construction index from 2 through 22 |
| `g` | Volume fraction of the phase of unit conductivity, fixed at $1/2$ |
| `rho` | Volume-fraction increment $g/(6n)$ |
| `X` | Scaled excess mean $g\delta$ |
| `Y` | Scaled second moment $g(V+\delta^2)$ about $g/3$ |
| `delta` | Excess of the spectral mean over $g/3$ |
| `V` | Spectral variance |
| `ratio_squared` | Squared normalized ratio $Y^2/X^3$ |

At this scale, $\delta$ changes with $n$. The first squared ratio is $1/6$ and the sequence decreases toward $4/27$. Section 8 also treats fixed shifts below $g/12$ with a different scale.

## Typeset the manuscript

With a full TeX Live installation, run both passes from the repository root so the source can find the figure and the code listings.

```sh
pdflatex -halt-on-error spectral-variance-v2-dylan-taylor.tex
pdflatex -halt-on-error spectral-variance-v2-dylan-taylor.tex
```

## Cite this work

Use the [preprint citation](CITATION.bib) for the mathematical results and the [dataset citation](CITATION-DATA.bib) when using the table. The [repository citation](CITATION.cff) identifies the verification programs and the preferred preprint citation.

Dylan Taylor reviewed the manuscript, proofs, calculations, code and results. OpenAI ChatGPT and Codex contributed extensively throughout the research, including to the mathematics. The [full contribution statement](CONTRIBUTIONS.txt) details the division of work and the limits of the checks.
