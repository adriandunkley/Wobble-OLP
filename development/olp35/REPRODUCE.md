# Reproduce the Wobble-OLP 3.5 checkpoint

These commands were checked against the retained Python entry points and archive layouts. The long experiments were not rerun while writing this guide. Download `Wobble_OLP35_analysis_and_models.zip` and `Wobble_OLP35_source_inputs.zip`, then extract both into the same new directory. Together they form the complete research package: a Git-only checkout can omit the large neural candidate views and replay inputs. The original package remains the comparison reference throughout.

## 1. Create a separate execution tree

After extracting both archives into one directory, the relevant layout is:

```text
PACKAGE/
  inputs/HARPS_RVBank_ver02.csv.zip
  inputs/Wobble_OLP34_real_HARPS_research.zip
  Wobble-OLP/development/olp34/
  Wobble-OLP/development/olp35/
```

Set the two absolute paths below. `OLP_REPLAY` must not already exist. Keep this shell open for subsequent sections.

```bash
set -euo pipefail
export OLP_PACKAGE=/absolute/path/to/extracted/PACKAGE
export OLP_REPLAY=/absolute/path/to/new/olp35-reproduction
export OLP_SOURCE="$OLP_PACKAGE/Wobble-OLP"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1

python3 - <<'PY'
import hashlib, json, os, shutil, zipfile
from pathlib import Path
package = Path(os.environ['OLP_PACKAGE']).resolve()
source = Path(os.environ['OLP_SOURCE']).resolve()
work = Path(os.environ['OLP_REPLAY']).resolve()
assert not work.exists(), 'Choose a new reproduction directory'
assert (source/'development/olp34/real_harps.py').is_file()
assert (source/'development/olp35/neural/candidate_views.npz').is_file(), 'Use both archives from the complete research package'
env = json.loads((source/'development/olp35/environment.json').read_text())
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
for name, expected in env['archive_sha256'].items():
    assert sha(package/'inputs'/name) == expected, name
for name, expected in env['protocol_sha256'].items():
    assert sha(source/'development/olp35'/name) == expected, name
work.mkdir(parents=True)
shutil.copytree(source, work/'repo', ignore=shutil.ignore_patterns('.git', '__pycache__'))
archives = [
    (source/'development/olp35/harps/prepared_inputs.zip', work/'prepared'),
    (source/'development/olp35/harps/numerical_outputs.zip', work/'saved_harps_outputs'),
    (source/'development/olp35/neural/replay_inputs.zip', work/'neural_replay'),
    (package/'inputs/Wobble_OLP34_real_HARPS_research.zip', work/'original_olp34'),
]
for archive, destination in archives:
    with zipfile.ZipFile(archive) as z:
        assert all((destination/n).resolve().is_relative_to(destination.resolve()) for n in z.namelist())
        z.extractall(destination)
print('Execution copy:', work/'repo')
print('Original package preserved:', package)
PY

export OLP_CODE="$OLP_REPLAY/repo/development/olp35"
```

HARPS, ESPRESSO and neural code import the corrected detector from the sibling `development/olp34` directory. Do not copy `olp35` alone. Neural scripts and some audits write beside their source files; the fresh execution tree above keeps those writes away from the retained package. New output directories below also prevent the HARPS runner from resuming an old calculation accidentally. Start another fresh tree after any protocol or detector change.

## 2. Match the CPU environment and fixed protocols

The general scientific runtime used Python 3.12.16. The neural job used a separately installed CPU PyTorch build. `environment.json` records both the observed general package inventory and the neural run's own version record. The relevant pinned versions are NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3, scikit-learn 1.8.0 and PyTorch 2.10.0+cpu. Matplotlib 3.10.8 is needed only for figure scripts; ReportLab 4.4.9 is needed only for the PDF renderer.

For a fresh Python 3.12 environment:

```bash
python3 -m venv "$OLP_REPLAY/venv"
source "$OLP_REPLAY/venv/bin/activate"
python -m pip install numpy==2.3.5 scipy==1.17.0 pandas==2.2.3 scikit-learn==1.8.0 matplotlib==3.10.8
python -m pip install torch==2.10.0+cpu --index-url https://download.pytorch.org/whl/cpu
```

HARPS used three worker processes, neural simulation used two, and the neural training code sets two PyTorch CPU threads. The shell variables above limit BLAS/OpenMP threads. Fixed seeds and versions support numerical reproduction; they do not guarantee bit-identical floating-point output across different platforms.

The current protocol SHA-256 values are:

| Module | SHA-256 |
|---|---|
| HARPS reconstruction | `d348bc2b417b96abf4ffbf09dcea73019174159fc63fc8422bbf2e486864884d` |
| ESPRESSO control | `f9fb3879442eb203488e846413528cf5da73dc824d24d246faa9a03e074a435a` |
| Conditional orbital fits | `78626b2593000cc5fccec4e35dfa5c7e9ceb7354c60197507bba01a272c23011` |
| Amended neural experiment | `84c98ce72e82eab61e4714b46458ee13a1cb05da73c2e8295d5041c8698ee539` |

The initial HARPS and neural protocols remain preserved. Their hashes are also checked by the setup block through `environment.json`; they are historical records, not the configurations for the current reruns. Hashes identify saved bytes and do not independently establish the time of a registration.

## 3. Reconstruct and analyse the historical HARPS cohorts

The setup block extracts the exact retained full and selected arrays into `prepared/full` and `prepared/scan`. To regenerate them from the verified raw ZIP in a separate directory:

```bash
python "$OLP_CODE/harps/prepare.py" \
  --raw "$OLP_PACKAGE/inputs/HARPS_RVBank_ver02.csv.zip" \
  --metadata "$OLP_CODE/harps/metadata" \
  --out "$OLP_REPLAY/raw_rebuilt"
```

That command uses the 551-name whitelist and the current amended protocol. It does not expand the target population. The following comparison checks the regenerated numeric input archives against those retained with the run:

```bash
python - <<'PY'
import hashlib, os
from pathlib import Path
root = Path(os.environ['OLP_REPLAY'])
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
for part in ['full', 'scan']:
    original = sorted((root/'prepared'/part).glob('*.npz'))
    rebuilt = sorted((root/'raw_rebuilt'/part).glob('*.npz'))
    assert len(original) == len(rebuilt) == 551
    assert {p.name for p in original} == {p.name for p in rebuilt}
    assert all(sha(p) == sha(root/'raw_rebuilt'/part/p.name) for p in original)
print('All full and scan NPZ hashes match')
PY
```

The preparation JSON retains correction lineage in the archived version, so it need not be byte-identical to a fresh reconstruction. The numeric input files are the comparison target.

Execute the complete detector and its post-scan annotations:

```bash
python "$OLP_CODE/harps/run_screen.py" \
  --prepared "$OLP_REPLAY/raw_rebuilt" --out "$OLP_REPLAY/harps_results" --workers 3
python "$OLP_CODE/harps/analyse_screen.py" \
  --results "$OLP_REPLAY/harps_results/screen_results.json" \
  --metadata "$OLP_CODE/harps/metadata" --out "$OLP_REPLAY/harps_results"
python "$OLP_CODE/harps/apply_posthoc_review.py" \
  "$OLP_REPLAY/harps_results/posthoc_followup.csv" "$OLP_REPLAY/harps_results/posthoc_review.csv"
```

Compare with the untouched `saved_harps_outputs` extraction. Expected completed-run counts are 551 targets, 17,556 peak rows, 52,198 full nights and 50,220 scanned nights, with no numerical failures; the detailed recorded values are in `harps/summary.json` and `harps/verification/input_hash_verification.json`. Runtimes and environment text are not equality targets.

The separate historical preparation check uses the recovered original scripts and original 30-star package:

```bash
python "$OLP_CODE/harps/verify_legacy_preparation.py" \
  --raw "$OLP_PACKAGE/inputs/HARPS_RVBank_ver02.csv.zip" \
  --metadata "$OLP_REPLAY/original_olp34/Wobble_OLP34/data" \
  --legacy-code "$OLP_CODE/harps/legacy_source" \
  --out "$OLP_REPLAY/legacy_preparation_check.json"
```

Its reference is `harps/verification/legacy_preparation_verification.json`: 551 decisions, 539 retained-night counts and all arrays in the 30 supplied NPZ files agreed in the recorded run.

## 4. Run the independent-instrument positive control

Use the bundled, validated 114-row Proxima ESPRESSO CSV. It contains two alternative reductions of the same exposures; the script analyses them separately.

```bash
python "$OLP_CODE/espresso/espresso_control.py" \
  --input "$OLP_CODE/espresso/inputs/proxima_espresso_faria2022.csv" \
  --out "$OLP_CODE/espresso/results"
```

The script writes the two 97-night tables, candidate CSV and `espresso_results.json` in the execution copy. Compare these with the original package's `espresso/results`. The table source, column mapping and instrument subsets are documented in `espresso/inputs/proxima_espresso_metadata.json`. Starting from the retained CSV is sufficient for the control; reacquiring external catalogue tables is a separate provenance check.

This is an independent-instrument control for Proxima. GJ798's PFS epoch velocities were not recovered, so there is no completed independent PFS fit to reproduce. The retained evidence and archive queries are under `external/`.

## 5. Refit the two previously discussed signals

The old and rebuilt target NPZs are bundled under `orbits/inputs`. These commands use explicit inputs and write fresh outputs:

```bash
python "$OLP_CODE/orbits/orbit_followup.py" \
  --original "$OLP_CODE/orbits/inputs/GJ798_original_olp34.npz" \
  --rebuilt "$OLP_CODE/orbits/inputs/GJ798_rebuilt.npz" \
  --out "$OLP_REPLAY/orbit_results"
python "$OLP_CODE/orbits/alias_followup.py" \
  --original "$OLP_CODE/orbits/inputs/HD103720_original_olp34.npz" \
  --rebuilt "$OLP_CODE/orbits/inputs/HD103720_rebuilt.npz" \
  --out "$OLP_REPLAY/orbit_results/HD103720_alias.json"
```

Compare with the original package's `orbits/results`. These are conditional, post-selection fits with jitter, alternative nuisance designs and the declared bootstrap. Numerical orbital fits do not supply independent detection significance or a measured true planetary mass.

## 6. Replay or retrain the amended neural experiment

The complete package includes `neural/candidate_views.npz`, safe NPZ weights, scored candidates, simulation cases and `neural/replay_inputs.zip`. The setup block already extracts the latter into `neural_replay`. To inspect the saved model without retraining, run the audit in the next section first.

For a complete regeneration and fresh fit, keep the current protocol unchanged and run:

```bash
python "$OLP_CODE/neural/train_vetter.py" all \
  --cadence-dir "$OLP_REPLAY/prepared/full" \
  --work "$OLP_REPLAY/neural_generated" --workers 2
python "$OLP_CODE/neural/score_requested_periods.py" \
  --cadence-dir "$OLP_REPLAY/prepared/full"
python "$OLP_CODE/neural/assess_run.py"
```

`all` runs generation, training and automatic real-target inference in sequence. Stage names `generate`, `train` and `infer` are also supported with the same required arguments. Generated per-star files go into `neural_generated`; merged views, weights, scores and reports go beside the copied neural source. `assess_run.py` appends interpretation and writes its assessment; it does not retrain or select a threshold. Compare numerical outputs with the original package's `neural/results_as_executed.json`, `scored_candidates.csv`, `series_metrics.csv` and `thresholds.json`.

The retained `initial_run` directory is a different, superseded learning task and must not be substituted for the amended run. Its preservation documents the failed first attempt. Neither run validates planet probabilities or a real-star discovery threshold.

## 7. Repeat the independent numerical audits

For the saved amended neural checkpoint, use explicit paths so the audit does not default to the initial run:

```bash
python "$OLP_CODE/review/audit_neural.py" \
  --run-dir "$OLP_CODE/neural" \
  --replay-dir "$OLP_REPLAY/neural_replay" \
  --output-name neural_replay_audit.json
python "$OLP_CODE/review/audit_espresso.py"
```

After a full neural regeneration, replace `--replay-dir` with `"$OLP_REPLAY/neural_generated"` and use a different output name, such as `neural_regenerated_audit.json`. The neural audit checks stored predictions, metrics, thresholds, split identities and corrected feature calculations; it does not retrain. The ESPRESSO audit checks the bundled epochs, nightly bins, nuisance ranks and retained result consistency; it does not repeat the Monte Carlo control. Audit outputs are written under the copied `review` directory.

The orbital helper also exposes its inexpensive mathematical checks:

```bash
python - <<'PY'
import os, sys
from pathlib import Path
sys.path.insert(0, str(Path(os.environ['OLP_CODE'])/'orbits'))
from orbit_followup import verify_math
print(verify_math())
PY
```

The broader orbital review is recorded in `review/orbit_audit.md`; no separate executable reproduces every editorial judgement in that review. The audit files distinguish numerical consistency from scientific validation. Reproducing the retained calculations also reproduces their calibration failures and unresolved data limitations.
