<p align="center">
  <img alt="per-person keystroke models: how much does fitting a model to one writer add?" src="docs/media/logo.svg" width="560">
</p>

<p align="center">
  Code, conditions and aggregate results of a study of per-person sequence models of keystroke behaviour,<br>
  compared with a same-structure shared model and with the writer's own Markov chain.
</p>

<p align="center">
  <a href="LICENSE-MIT"><img alt="Code: MIT or Apache-2.0" src="https://img.shields.io/badge/code-MIT%20%7C%20Apache--2.0-2f6f9f"></a>
  <a href="LICENSE-docs"><img alt="Records and results: CC BY 4.0" src="https://img.shields.io/badge/records%20%26%20results-CC%20BY%204.0-d66e28"></a>
  <img alt="Python 3.11 and 3.14" src="https://img.shields.io/badge/python-3.11%20%7C%203.14-4b8bbe">
  <img alt="NumPy 2.4 and 2.5" src="https://img.shields.io/badge/numpy-2.4%20%7C%202.5-4d77cf">
  <img alt="Data: not redistributed" src="https://img.shields.io/badge/data-not%20redistributed-5c5c5c">
  <a href="https://doi.org/10.5281/zenodo.24395568"><img alt="DOI 10.5281/zenodo.24395568" src="https://img.shields.io/badge/DOI-10.5281%2Fzenodo.24395568-1682d4"></a>
</p>

<p align="center"><b>English</b> | <a href="README.ja.md">日本語</a></p>

This repository accompanies the manuscript *Per-person sequence models of keystroke behaviour: what remains of the gain
against stronger comparisons* (Mikoto Miura). It holds the symbolization kit, the fitting and evaluation code of the
four analyses and the twenty-three later checks, the conditions committed before each computation, the aggregate and
synthetic results, and the LaTeX sources of the manuscript and its supplement (Online Resource 1).

## The finding in one figure

<p align="center">
  <img alt="Two panels over the number of training units k. Left, on a log scale: the per-person 3-state HMM gains
       0.01 to 0.19 nats per symbol over its shared model, while the 3-state AR-HMM, the 1-state AR-HMM and the joint
       choice gain about 2e-4 to 2e-3. Right: the 3-state HMM loses about 0.5 nats to the writer's own chain, while
       the AR-HMMs and the joint choice stay slightly above it" src="docs/media/results.svg" width="100%">
</p>

- **Against a weak comparison the gain looks large.** In CoAuthor, a per-writer three-state HMM beats a shared model
  of the same structure by up to 0.19 nats per symbol (panel a, red), but that structure loses to the writer's own
  first-order Markov chain by about 0.5 nats (panel b, red).
- **Against a stronger comparison little remains.** With a stronger structure and the shrinkage chosen on other
  writers (orange), about 5 &times; 10<sup>-4</sup> nats per symbol remains at five and fifteen training sessions,
  no more than the shared model gains when its own smoothing is removed.
- **The remainder neither shows nor rules out per-person differences.** Synthetic writers without per-person
  differences left a similar remainder, and planted differences up to 3 &times; 10<sup>-2</sup> were not reliably
  detected. The manuscript gives the other readings (the symmetric refit, CS1) and every limit.
- **Later checks narrow both points (checks 20 to 23, post hoc).** With the smoothing of both sides matched, about
  3 to 5 &times; 10<sup>-3</sup> nats remained, more than any of the simulated panels without per-person differences
  left (at most 4.2 &times; 10<sup>-4</sup>); planted differences of 10<sup>-2</sup> were detected reliably at fifteen
  sessions but, for one of the two generators, not at five, and what the remainder reflects stays open. In windows that do not overlap, the per-person
  three-state HMM beats its shared model for every writer (not checked by simulation), but once both sides are tuned its lead over the strongest
  chain of the same writer is not clear (12 and 11 of 17 writers; both intervals include 0).

The plotted values are medians over the 17 writers of the 15-session CoAuthor panel, read from
`paper/figdata/` (Figure 3 of the manuscript); `tools/readme_media.py --check` confirms that the figure above holds
exactly those values.

## How a keystroke log becomes a sequence

<p align="center">
  <img alt="Animation: made-up key presses scroll by; a 30-second window ends at the current second; the window's two
       smoothed composites x and y move a dot over a 5 by 5 grid; the cell under the dot is the symbol of that second,
       appended to the sequence that the models predict" src="docs/media/symbols.gif" width="100%">
</p>

Every second, five features of the key presses in the preceding 30 seconds (flight time, deletions, bursts, pauses)
are combined into two smoothed values *x* and *y*; the cell of a 5 &times; 5 grid they fall in is the symbol of that
second, and symbol 25 marks the first typing after a run of deletions. Only the time and the category of each key
press are used; no characters are read. The animation runs [`kit/symbols`](kit/symbols/README.md) on made-up key
presses (seed 20261120); it illustrates the coding and is not a result.

## What is compared

<p align="center">
  <img alt="Flow: public keystrokes, kit/symbols, earlier sessions where three models are fitted, later sessions where
       each is scored by the log-probability of the next symbol. The three models are the per-person model pulled
       toward the shared one, the shared model of the same structure fitted on other writers, and the writer's own
       Markov chain. Structure and shrinkage are chosen on other writers" src="docs/media/pipeline.svg" width="100%">
</p>

Each model is scored on a writer's later sessions by the mean log-probability it gives to the symbols that actually
follow (nats per symbol; higher is better). The structure and the shrinkage of the per-person model are chosen on
the other writers, never on the held-out sessions of the writer being scored.

## Where each part of the manuscript comes from

| Manuscript (Online Resource 1, S8) | Directory under `experiments/` | Main scripts |
|---|---|---|
| Analysis 1: per-person 3-state HMM vs. shared model and own chain | `20261103-coauthor-per-person` | `perperson.py`, `hmm.py`, `build_obs.py` |
| Analysis 2: structures and &tau; &le; 10<sup>4</sup> chosen on other writers | `20261104-coauthor-ml-improve` | `ml.py`, `hmm2.py`, `hmm_b.py`, `data.py` |
| Analysis 3: extended &tau; grid and joint choice | `20261104-timeseries-tau-extend` | `ml.py`, `hmm2.py`, `data.py` |
| Analysis 4: prior mode and smoothing effect | `20261106-tau-mode-candidate` | `ml.py`, `hmm2.py` |
| Check 1: unsmoothed and non-overlapping symbols, pseudo-residuals (S13) | `20261107-unsmoothed-residual-check` | `build_variants.py`, `fit.py`, `residual.py` |
| Check 2: structure compensation (S12) | `20261107-structure-deficit-test` | `ml.py`, `hmm2.py`, `forms.py` |
| Check 3: synthetic sensitivity, first null (S10) | `20261110-per-person-sensitivity` | `synth.py`, `run_synth.py`, `analysis.py` |
| Check 4: prior-mode decomposition on synthetic writers (S10) | `20261111-sensitivity-mode-decomposition` | `decomp.py`, `run_decomp.py` |
| Check 5: ten seeds per level, false-alarm rates (S10) | `20261112-sensitivity-ten-seeds` | `ten.py` |
| Check 6: prior mode as a candidate (S6) | `20261111-mode-in-selection` | `sel.py` |
| Checks 7 and 8: choice by the mean, pause share (S6) | `20261111-objective-and-pause` | `obj.py` |
| Checks 9, 10 and 12: writer split, smoothing checks, score without first symbols (S9, S4) | `20261112-selection-split-and-smoothing` | `ab.py`, `compute.py`, `sym.py`, `ctrl.py`, `r7.py` |
| Check 11: second null (S10) | `20261113-null-from-shared` | `fit_m0.py`, `null.py` |
| Check 13: identification in one-state transition tables, first and second version (S14) | `20261122-per-person-weight-eye`, `20261126-per-person-weight-eye-v2` | `eye.py`, `gen.py`, `run_eye.py`, `realdata.py` |
| Check 14: comparison of steps in unsmoothed symbols (S15) | `20261127-window-overlap-dose` | `load_dose.py`, `drive.py`, `analyze.py`, `readings.py` |
| Check 15: frequency tilt and synthetic writers (S16) | `20261130-gain-source` | `fcore.py`, `rd.py`, `score.py`, `analyze.py` |
| Check 16: empirical Bayes estimate of the shrinkage, post hoc (not in the sources under `paper/`) | `20261217-paper3-empirical-bayes-shrinkage` | `eb.py`, `vb.py`, `report.py` |
| Check 17: gain and remainder at the same base smoothing, with intervals, post hoc (not in the sources under `paper/`) | `20261217-paper3-ratio-same-smoothing` | `ratio.py` |
| Check 18: the same comparisons on records of the same writers taken about 28 days apart (UB keystroke dataset), post hoc (not in the sources under `paper/`) | `20261223-paper3-ub-cross-day` | `ml.py`, `ub_adapter.py`, `build_obs.py`, `holdout.py` |
| Check 19: what the symbols stand for in the raw key presses (CoAuthor), post hoc (not in the sources under `paper/`) | `20261230-paper3-symbol-behavior` | `behavior.py` |
| Check 20: remainder with the smoothing of both sides matched, on synthetic writers without and with differences, post hoc (not in the sources under `paper/`) | `20261231-matched-smoothing-null` | `matched.py` |
| Check 21: the same with a true model outside the candidates (five states), post hoc (not in the sources under `paper/`) | `20261231-null-outside-candidates` | `outside.py` |
| Check 22: non-overlapping windows, and the main coding, against tuned chains of the same writer, post hoc (not in the sources under `paper/`) | `20261231-nonoverlap-tuned-baselines` | `tuned.py` |
| Check 23: non-overlapping windows with the pseudo-counts of both sides tuned, post hoc (not in the sources under `paper/`) | `20261231-nonoverlap-both-tuned` | `both.py` |
| CS1 holdout draw and conversion | `20261104-cs1-landscape` | `make_holdout_cs1.py`, `build_cs1.py` |
| CoAuthor conversion and holdout draw (upstream) | `20261031-*`, `20261101-*`, `20261102-*` (scripts only) | `convert.py`, `add_feat.py`, `build_coauthor.py`, `make_holdout.py` |

Every experiment directory has `conditions*.md` (committed before its code or, for reanalyses of stored values,
before its computation), `notes.md` (what was run and found), `SEED`, `run.sh` and `results/` with the aggregate
values, the self-tests and the mutation tests. Check 19 is a small exception: it uses no random numbers, so it has no
`SEED`; its self-test runs at the start of `run.sh` and prints its result, and it has no mutation tests. In checks 21 to 23 the conditions and the code were committed together,
before the computation; their seeds are given in the conditions instead of a `SEED` file, and check 21 reuses the
self-test of check 20 and has no mutation tests of its own. These records are in Japanese, as they were written; the manuscript is
the English account, and [`docs/conditions-summary.md`](docs/conditions-summary.md) summarizes every conditions
document in English with its first commit time (the Japanese originals are authoritative).

## Repository map

```
experiments/          the 29 experiment directories above (code, conditions, notes, aggregate results)
kit/symbols/          the symbolization kit: adapters, symbolizer, constants, self-test, conformance test,
                      per-record SHA-256 of the symbols of every CoAuthor session and CS1 2021 assignment
paper/                LaTeX sources of the manuscript and Online Resource 1, figure data (paper/BUILD.md)
docs/                 conditions summary in English, README figures
tools/                checks of this release (verify.sh) and the figure script
gse-commits.tsv       for every file: the commit and time (UTC) at which it first and last entered the
                      development repository
gse-source.tsv        the development commits this release was copied from
```

## Checks

```
bash tools/verify.sh                 # anyone: needs python3 with NumPy and git
bash tools/verify.sh "$DATA_DIR"     # with the public data downloaded (layout below)
```

`verify.sh` exits with 0 only if all of these pass:

1. **Kit**: the self-test, and the conformance test that symbolizes 300 synthetic key-press sequences and compares
   every row, bit for bit, with traces from the implementation used in the analyses; the synthetic inputs are
   regenerated from their seed and must equal the shipped file.
2. **SHA-256 records** (`tools/check_pins.py`): each experiment that reuses another's code loads it through a
   `pinned*.py` module that stops if a loaded file differs from the value fixed in its conditions; all eight import.
   Every file recorded in a `results/provenance*.json` that is part of this release has the recorded SHA-256 (as
   released, or with CRLF line ends for the runs on Windows), with four listed exceptions, each edited after its run:
   `sens_report.py` was extended to read six added replicates; the docstring of the first `d9.py` of S14 was corrected;
   the conditions of S15 were moved to an eighth version that only places the prespecified sentences in the manuscript
   (a recorded deviation); in this release the `run.sh` of check 18 points to `$DATA_DIR` for the UB archive.
   Positive controls change one byte and expect a failure.
3. **README figures** (`tools/readme_media.py --check`): the figure above equals the manuscript's figure data.
4. **Release check** (`tools/check_release.py`) and its positive controls: no raw data, no writer identifiers, no
   container as large as a panel (9 writers or more) outside the listed synthetic places, no secret or local path, in
   the files and in the commit metadata. It looks for shapes, not meaning.
5. With `DATA_DIR`: the per-record hashes of the kit against the raw CoAuthor and CS1 2021 files.

## Rerunning

You need Python 3 with NumPy (the runs used Python 3.11.9 with NumPy 2.4.4 on Windows and Python 3.14.4 with NumPy
2.5.2 on macOS; each `results/provenance.json` records its versions) and the public data:

| Data | Where to get it | Place it at |
|---|---|---|
| CoAuthor v1.0 | <https://coauthor.stanford.edu> (the session archive and the two metadata sheets) | `$DATA_DIR/coauthor/raw/` |
| CS1 keystrokes, 2021 release | Harvard Dataverse, doi:[10.7910/DVN/BVOF7S](https://doi.org/10.7910/DVN/BVOF7S), version 7.0 | `$DATA_DIR/cs1/raw/2021/keystrokes.csv` |
| UB keystroke dataset (check 18 only) | from its authors (Sun, &Ccedil;eker and Upadhyaya, 2016), under a data-use agreement that does not permit redistribution | `$DATA_DIR/UB_keystroke_dataset.zip` (or set `UB_ZIP`) |

The SHA-256 of each file used is in the manuscript's Online Resource 1 (S3) and in the `run.sh` that reads it (for
the UB archive, in `20261223-paper3-ub-cross-day/run.sh` only).

**Symbols only.** The kit needs only the standard library:

```
cd kit/symbols/hashes
python3 -I hashes.py check coauthor "$DATA_DIR/coauthor/raw/coauthor.zip" coauthor_sha256.csv
python3 -I hashes.py check cs1 "$DATA_DIR/cs1/raw/2021/keystrokes.csv" cs1_2021_sha256.csv
```

prints the number of records and of mismatches; equal hashes mean your symbols are the ones the analyses read.

**The analyses.** Each `run.sh` is the record of what was run: it checks the SHA-256 of its inputs, runs the
self-test and the mutation tests before the computation, and writes per-writer values outside the repository
(`$DATA_DIR/landscape/`) and only aggregates to `results/`. The conversion that the analyses read calls the replay
tool `gse-replay` (SHA-256 `26cae610…33bb3`), whose source is released with the estimator in
[stall-runup-equivalence](https://github.com/mikotomiura/stall-runup-equivalence)
(doi:[10.5281/zenodo.24026278](https://doi.org/10.5281/zenodo.24026278)); the run scripts expect it at
`$DATA_DIR/klicke/bin/gse-replay`. Some run scripts also check that the work tree is the committed one, or an input
manifest hash given by the authors at the time; those checks belong to the record and can be removed in a copy. The
order is the order of the table above (directory names are dates).

## What is not here, and why

- **The data and per-writer values of real writers.** Anyone can recompute them from the public data with this code,
  so the release is limited to aggregate and synthetic values. Synthetic writers of the sensitivity checks and the
  nulls are kept per writer (`results/replicates/`); they are made up by the code. Aggregates include, as in the
  manuscript, ranges over writers such as the pause share. For S14 the four real-data files of
  `20261126-per-person-weight-eye-v2/results/realdata/` that hold per-writer values (`main.json`,
  `main_before_fix.json`, `pre.json`, `pre_before_fix.json`) are left out; `realdata.py` recomputes them. The UB
  dataset of check 18 is not public: its authors share it under an agreement that does not permit redistribution,
  so only aggregates computed from it (medians, quartiles, shares, counts and intervals over writers, without the
  smallest or largest value) are released; the run wrote its per-writer values outside the repository.
- **The lists of holdout writers.** The scripts redraw them from the data with the seeds in `SEED`
  (`make_holdout.py`, `make_holdout_cs1.py`; for check 18, `holdout.py` from the file names in the UB archive).
- **The rest of the development repository.** The experiments were copied from a private repository; the commit ids
  in the records refer to it and are given for the authors' own checks. `gse-commits.tsv` gives, for each file, when
  it was first and last committed there, so that a reader can compare when each set of conditions and each result
  was committed.
- **Files that differ from the development copy:** in `paper/supplement.tex` two header comment lines are shortened
  and an empty header line is left in place; in the self-tests and mutation records of S14 (`results/v1/` and
  `results/hpz2/v1/` of the two weight-eye directories, 30 files) the start of absolute paths on the computers used
  is replaced by `<checkout>` or `<DATA_DIR>`; in `20261122-per-person-weight-eye/conditions.md` two passages about
  the manuscript's handling are replaced by a bracketed note (the SHA-256 recorded under `conditions` in its
  provenance files is that of the original); in the `conditions.md` of the two checks of 2026-12-17 the name of a
  manuscript version and a path that contains it are replaced by a bracketed note (the SHA-256 recorded as
  `conditions_sha256` in their provenance files is that of the original); in check 18 the default location of the UB
  archive in `run.sh` (a path on the computer used) is replaced by `$DATA_DIR/UB_keystroke_dataset.zip` (the SHA-256
  in its provenance file is that of the script as run), and the name of a manuscript version in two headings of
  `notes.md` is replaced by a bracketed note; in the `conditions.md` of check 19 the name of a manuscript version is
  replaced by a bracketed note, and so is the one in the `conditions.md` of check 20. Every other file is byte-identical to the commits in `gse-source.tsv`.

## Citation and license

Please cite the archive (all versions, doi:[10.5281/zenodo.24395568](https://doi.org/10.5281/zenodo.24395568); `CITATION.cff`) and
the manuscript. Code (`tools/`, the Python files of `kit/symbols/`, the scripts under `experiments/`) is licensed
under MIT or Apache-2.0 at your option; records, results, figures and documents under CC BY 4.0 (`LICENSE-docs`). The
datasets keep their own terms: CoAuthor (Lee, Liang and Yang, CHI 2022) and the CS1 keystroke data (Edwards, Hart and
Shrestha, Journal of Educational Data Mining, 2023), and the UB keystroke dataset (Sun, &Ccedil;eker and Upadhyaya, IEEE
WIFS 2016), which is available only from its authors.
