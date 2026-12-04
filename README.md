# Short terminal paths and sharp cell boundaries in $K_{2,t}$-minor-free graphs

Verification code for the article *Short terminal paths and sharp cell boundaries in $K_{2,t}$-minor-free graphs* by Marek Gałązka and Hanna Wdowicka.

The Python scripts enumerate finite examples of the terminal-path closure, compute boundaries of cells, and test the distance-domination constructions. The general bounds are proved in the article.

## Requirements and execution

Python 3.10 or newer, with no third-party packages. Keep all scripts in the same
directory because the colouring verifier imports the independent minor oracle
and graph constructors from earlier scripts. The extremal-construction verifier
uses the distance and path routines from `proof_audit_checks.py`.

```bash
python3 verify_boundary_bounds.py
python3 verify_extension.py
python3 verify_colouring.py
python3 verify_bouquet_lower.py
python3 proof_audit_checks.py
python3 verify_revision.py
python3 verify_extremal.py
```

Each script writes its associated JSON file. Deterministic random seeds are
recorded in the scripts and reports. Elapsed times depend on the machine.

## Scope

| Script | Object checked | Recorded coverage |
|---|---|---|
| [`verify_boundary_bounds.py`](verify_boundary_bounds.py) | Pairwise interface bounds | 207,387 connected-set pairs; 622,161 inequalities ([results](verification_results.json)) |
| [`verify_extension.py`](verify_extension.py) | Product recurrence, global boundaries, explicit constructions | 131,068 closure inequalities; 21,930 boundary inequalities; 480 Voronoi instances; 12 ladder chains; 6 iteration examples ([results](extension_verification_results.json)) |
| [`verify_colouring.py`](verify_colouring.py) | Monochromatic-component contractions, witness probabilities and exponential closure bound | 35,634 exhaustive and 2,880 sampled colouring outcomes; 34 exact rational probability equalities; 8 nonvacuous constructed bounds ([results](colouring_verification_results.json)) |
| [`verify_bouquet_lower.py`](verify_bouquet_lower.py) | Actual DomSet lower-bound construction | 128 parameter instances; direct balls, unique maximum choices, dominating sets and packing certificates; largest graph 9,911 vertices ([results](bouquet_lower_verification.json)) |
| [`proof_audit_checks.py`](proof_audit_checks.py) | Closure inequalities, incidence and boundary bounds, local domination | 772 connected labelled graphs of order at most five, 32 lower-bound instances and 78 cell-localisation checks ([results](proof_audit_results.json)) |
| [`verify_revision.py`](verify_revision.py) | The introductory nine-vertex graph, an ordinary ladder and the finite constants | Two closure steps, the ten-vertex boundary and exact rational constants ([results](revision_verification.json)) |
| [`verify_extremal.py`](verify_extremal.py) | Joint closure lower bound and exact boundary for optimal Voronoi centres | 25 single closures, 25 iterated closures, 125 boundary and packing instances, 11 exact small-instance minor checks and 5 positive controls ([results](extremal_results.json)) |

The original minor oracle enumerates connected partitions, contracts them, and counts
common neighbours. It does not assume the leaf-contraction or random-colouring
proof. The probability checks use exact rational arithmetic. The lower-bound
verifier checks strict uniqueness of each forced maximum, so the checked
witnesses do not depend on identifier tie-breaking. The extremal verifier independently searches for a pair of connected poles for a
forbidden minor on graphs of order at most ten. In the boundary tests it constructs
the Voronoi cells from graph distances and checks minimum domination by a packing
of vertices at pairwise distance at least $2k+1$.

There are no external empirical datasets. OpenAI’s ChatGPT/Codex assisted in developing extremal constructions, drafting
proofs, searching for counterexamples and preparing verification code.
The mathematical claims and the scope of the finite checks should be assessed
from the proofs and executable sources, respectively.

## Reproducibility

The JSON files record the checks accompanying the manuscript. Running the
scripts replaces these files with new results; elapsed-time fields may differ.
When citing this code in a manuscript, identify the exact Git commit.
