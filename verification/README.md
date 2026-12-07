# Checking the circumradius minima

Run the commands below from this directory. The compact checks take seconds. To reconstruct the computational lower bounds from the geometry and the finite searches, run the five-point algebra and both Linux replays below. The scripts need no other part of the research repository.

## Quick replay

Python 3.11, SymPy 1.11.1 and mpmath 1.2.1 suffice. On a system with these packages already available, use that interpreter directly. Otherwise the following commands create an environment outside the archive.

```sh
shasum -a 256 -c SHA256SUMS
workdir=$(mktemp -d)
python3.11 -m venv "$workdir/venv"
"$workdir/venv/bin/python" -m pip install sympy==1.11.1 mpmath==1.2.1
unset PYTHONOPTIMIZE
PYTHONDONTWRITEBYTECODE=1 "$workdir/venv/bin/python" quick.py
```

On Linux, `sha256sum -c SHA256SUMS` also checks the manifest. Keep Python assertions enabled in every replay. The quick check took 8 seconds on the preparation machine after installation. Its substantive output is

```text
Five points: 17136 named colourings, 2856 partitions, 36 excluded orbits; 4 radii.
Six-point witness: 5 radii, multiplicities [2, 8, 4, 4, 2].
Seven-point witness: 8 radii, multiplicities [4, 3, 3, 9, 4, 3, 6, 3].
Five-point partitions: 99, 212, 168, 62. Six-point join: [125820, 32550, 3766, 30, 0]
Archived seven-point decisions: 2578120 -> 105213 -> 849 -> 7 -> 0.
```

This reruns the full five-point SymPy proof, including the exceptional real case. It constructs the six- and seven-point witnesses twice, checks the five earlier lattice examples, enumerates the four lists of five-point partitions, recomputes the six-point join from the saved list of 46 orders, and recomputes the special hyperbola resultant. For seven points it reads the compressed mask and solver decisions, checks their coverage, counts and hashes, and checks that the seven final case records account for every survivor. The quick run reads the recorded decisions of the large solver jobs. The full replay below asks the solvers again.

## Linux dependencies

The recorded proof environment was Debian 12 on x86-64. Its versions are in `six-seven/evidence/versions.json`: Python 3.11.2, SymPy 1.11.1, mpmath 1.2.1, Z3 4.8.12, cvc5 1.0.3, Singular 4.3.1p3, GCC 12.2.0, and fplll-tools 5.4.4. Both shell replays select Debian's `/usr/bin/python3`. As root on Debian 12 the installation command is

```sh
apt-get install python3 python3-sympy python3-mpmath python3-z3 cvc5 singular fplll-tools g++ libgomp1
```

Use Bash for the commands below. The combined runtime of the provided long commands was not measured during preparation. Allow minutes for the base or final-case replay and hours for the exhaustive replay on a parallel Linux host. The archived independent review, including several extra checks, ran for about 41 minutes. Solver timeouts and elapsed times depend on concurrency. A failed comparison or an unknown at a required exclusion calls for inspection.

## Five points in characteristic zero

The primary proof already runs as part of `quick.py`. The following commands also rerun the independent Singular computation in direct point coordinates and the independent real-identity check. A temporary output directory keeps the fresh timing records separate from the originals. The direct calculation schedules up to 37 cases concurrently. It took 54 seconds on the original parallel run. The real-identity check is a short symbolic job.

```sh
set -eu
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
bundle=$(pwd)
resultdir=$(mktemp -d)
(
  cd "$resultdir"
  /usr/bin/python3 "$bundle/five/verify_direct_zw.py"
  /usr/bin/python3 "$bundle/five/verify_bridge_and_real.py"
)
```

Expect 35 unit ideals over the rationals, one non-unit ideal of dimension one for word `0011221220`, and a non-unit four-radius positive control. The real check ends with `ALL BRIDGE AND REAL-CASE CHECKS PASSED!`. Compare `five/direct_zw_all36_results.json` and `five/bridge-and-real.txt`. The primary slope elimination and its controls have a separate record in `five/evidence/geometry.json`.

## Six and seven points

From this directory run

```sh
set -eu
unset PYTHONOPTIMIZE
LANEC_WORKERS=24 bash six-seven/replay.sh
LANEC_WORKERS=32 LANEC_SHARDS=16 bash six-seven/replay_seven.sh --full
```

1. The base replay rebuilds the witnesses, the 2,376 four-colour choices with each solver, and their six-point joins. Expect 46 retained orders and zero completions. It audits the five- and six-colour order lists, enumerates seven-point words from the six-colour palette, and checks all 26 survivors in both solvers. The terminal summary is in `six-seven/evidence/base-replay.txt`.
2. The full replay starts by checking the archived decisions and recalculating the two hyperbola-order exclusions and the five algebraic exclusions. It also exercises the eight-radius witness as a positive control for the sign join. To run just this portion, use `bash six-seven/replay_seven.sh` without an argument. Expect the message in `six-seven/evidence/seven-replay.txt`, and four regenerated Singular inputs matching `six-seven/evidence/singular/`. The default mode stops after these checks. That message appears **before** the exhaustive extension when running with `--full`.
3. With `--full` the script additionally verifies the seven-colour order lists and the completeness of every restricted local mask list, reconstructs all 16 enumeration shards, compares their counts and hashes to `seven7-shapes.json`, rebuilds the sign join, and runs both the fixed and full seven-point systems. The final expected line is `Both solvers exclude every residual word outside the verified algebraic cases.` The reference reduction is 2,578,120 words to 105,213, then 849, then seven. The script accepts different intermediate timeout histories if both solvers ultimately exclude every required word. The completed run must exit successfully.

The shell scripts use temporary directories. Lower `LANEC_SHARDS` to reduce the number of concurrent shard processes (all 16 shards are still required). At seven colours each running enumeration process uses about 540 MiB for its prefix array alone. The saved local tables are inputs to coverage queries: each such query prohibits all listed possibilities and must reject the complement. The proof uses these coverage checks even when the original order or mask search included unknowns. The 2.58 million words themselves are generated during replay.

## Reading and rechecking the independent evidence

| File under `independent/` | What the record establishes |
| --- | --- |
| `witnesses_indep.json` | All determinant checks, exact radius multiplicities and ranked words in direct coordinates. |
| `h6_and_spectra_indep.json` | Independent five-point representatives, 44 orders under the stronger symmetric comparison, empty joins on 44 and 46, coverage of all 442 larger-colour local partitions. |
| `seven_enum_p6.json`, `seven_enum_p7.json`, `orient_join_indep.json` | Counts from a separately implemented extension and sign join. |
| `orient_all_45453.json` | All restricted five-point sign lists audited independently in cvc5, 255.51 seconds on the 56-vCPU Linux host (worker count unrecorded). |
| `stage1-full.txt`, `stage1_all_104364.json` | Independent cvc5 exclusion of 104,364 words, with 160,285 infeasible masks and four direct sign contradictions, 699.44 seconds with 52 workers on the same host. |
| `seven_solvers_indep.json` | Both solvers on the 26 smaller-palette words, 2,004 first-pass exclusions, and all 842 exclusions in the next pass. |
| `five_hyperbola_indep.json`, `final7-partial.txt`, `word7_indep_lll99.json` | Five independent hyperbola contradictions, four archived Singular inputs giving the unit ideal, and separate branch calculations for words 6 and 7. The partial log stops after word 6. The separate word-7 run took 102.11 seconds. |

The independent directory includes the witness, six-point and Stage-1 scripts as well as the C++ enumeration and join, the seven-point solver checks, and both final-case verifiers. For the independent enumeration, join and solver checks, run `bash independent/replay_join.sh` on Debian with the dependencies above. This compiles both C++ programs, builds their input files, and prints its temporary output directory. The default orientation sample has 2,000 rows. Set `ORIENT_SAMPLE=45453` to recheck every restricted table.

For the five hyperbola cases and the direction branches, run `/usr/bin/python3 independent/verify_final7_independent.py --laneC six-seven --witness-json independent/witnesses_indep.json`. The archived transcript stops after word 6. Run `/usr/bin/python3 independent/verify_word7_nofplll.py` for the separate successful word-7 reduction.

For the two checks below, adjust `--workers 48` and `--workers 52` to fit your machine. The join script accepts `LANEC_WORKERS` for the same purpose.

```sh
set -eu
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
resultdir=$(mktemp -d)
/usr/bin/python3 independent/verify_h6_independent.py --laneC six-seven \
  --witness-json independent/witnesses_indep.json --workers 48 --ms 25000 \
  > "$resultdir/six.txt"
/usr/bin/python3 independent/verify_stage1_all104364.py \
  --decisions six-seven/evidence/seven-decisions.tsv.gz --workers 52 --ms 15000 \
  > "$resultdir/stage1.txt"
/usr/bin/python3 - "$resultdir" <<'PY'
import json, sys
from pathlib import Path
for logfile, record in [('six.txt', 'h6_and_spectra_indep.json'),
                        ('stage1.txt', 'stage1_all_104364.json')]:
    text = (Path(sys.argv[1]) / logfile).read_text()
    actual = json.loads(text[text.index('\n{') + 1:])
    expected = json.loads((Path('independent') / record).read_text())
    for result in (actual, expected):
        result.pop('elapsed_sec', None)
    assert actual == expected, logfile
print('Both independent result records agree.')
PY
```

The compressed decision tables, hashes and logs document solver outcomes. A full replay trusts the implementation of the geometric constraints, the exhaustive enumerators, the arithmetic libraries and the solver or CAS. No kernel-checked proof of the three finite values is included.
