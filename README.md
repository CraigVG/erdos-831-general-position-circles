# Small values of the minimum number of distinct circumradii

Craig Vander Galien, independent researcher · [ORCID](https://orcid.org/0009-0002-7714-2210)

For a set of points in the plane with no three collinear and no four concyclic, count the distinct circumradii of all triangles with vertices in the set. The minimum count is **4 for five points, 5 for six points and 8 for seven points**. The paper gives attaining configurations and computer-assisted lower bounds. The asymptotic growth in Erdős problem 831 remains open.

Sallerk supplied the five-point construction, narrowed the five-point search to seven outstanding cases, and gave the exceptional real obstruction. The preprint describes the new finite determinations and credits that earlier work. [Problem and discussion](https://www.erdosproblems.com/831)

[Read the preprint (PDF)](note.pdf) · [Verification instructions and dependencies](verification/README.md)

Cite version 1.0.0 using [DOI 10.5281/zenodo.24939294](https://doi.org/10.5281/zenodo.24939294). [All versions](https://doi.org/10.5281/zenodo.24939293)

## Reproduce the short check

With Python 3.11, run from the repository root:

```sh
python3.11 -m venv .venv
.venv/bin/python -m pip install sympy==1.11.1 mpmath==1.2.1
cd verification
shasum -a 256 -c SHA256SUMS
env -u PYTHONOPTIMIZE PYTHONDONTWRITEBYTECODE=1 ../.venv/bin/python quick.py
```

On Linux, `sha256sum -c SHA256SUMS` also works. The short check reconstructs the three witnesses, reruns the five-point calculation, checks the six-point join, and audits the archived seven-point solver decisions. The full Linux replay regenerates the exhaustive enumeration and reruns the solvers. Commands and expected results are in the verification instructions.

## Paper and attribution

Build `note.tex` with Tectonic. The figure is included as `witness-figure.tex`. The paper discloses the roles of Claude, Codex and Gemini. Craig Vander Galien takes responsibility for the work. This is a preprint.

Original text, figures and verification records are licensed under CC BY 4.0. Original code is licensed under the MIT License. See [LICENSE](LICENSE).
