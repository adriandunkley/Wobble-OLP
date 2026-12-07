"""Package the fixed neural run and record its scientific limitations.

This script does not train, adjust a threshold, or modify numerical predictions.
"""
import hashlib,json,shutil,zipfile
from pathlib import Path
import pandas as pd

HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def pct(x):return f'{100*x:.2f}%'

def main():
    p=HERE;r=json.loads((p/'results.json').read_text());cfg=json.loads((p/'protocol.json').read_text())
    if 'post_run_assessment' not in r:shutil.copy2(p/'results.json',p/'results_as_executed.json')
    auc=r['models']['shuffled_fusion']['test']['candidate_roc_auc']
    r.update(frozen_one_sided_control_pass=r['shuffled_control_pass'],reversed_auc=1-auc,two_sided_distance_from_chance=abs(auc-.5))
    r['shuffled_control_pass_interpretation']='Frozen one-sided AUC criterion only; never interpret this boolean as a passed leakage test. Inspect direction and distance from chance.'
    r['post_run_assessment']='Interpretation fields appended after fixed execution; numerical model scores, thresholds and metrics unchanged. Original JSON retained in results_as_executed.json.'
    r['validation_status']='REVISE: fresh-cadence null false positives exceed the calibration target; shuffled-label control fails; no empirical planet confirmation.'
    rows=pd.read_csv(p/'scored_candidates.csv');cases=pd.read_csv(p/'series_metrics.csv')
    rank={'candidates':len(rows),'valid_tracks':int(rows.track_valid.sum()),'masked_tracks':int((~rows.track_valid).sum()),
          'minimum_valid_track_residual_dof':int(rows.loc[rows.track_valid,'track_residual_dof'].min()),
          'valid_tracks_have_full_rank':bool((rows.loc[rows.track_valid,'track_rank_track']==rows.loc[rows.track_valid,'track_track_columns']).all()),
          'interpretation':'Full rank and positive degrees of freedom establish the conditional WLS calculation only; learned transformations and correlated noise remain outside these formal errors.'}
    (p/'track_rank_audit.json').write_text(json.dumps(rank,indent=2)+'\n')
    rows[['target','case_id','candidate_rank','track_rank_nuisance','track_rank_track','track_track_columns','track_residual_dof','track_valid']].to_csv(p/'track_rank_audit.csv',index=False)
    r['track_rank_audit']=rank
    scores=json.loads((p/'real_target_scores.json').read_text());alias=[x for x in scores if x['target']=='HD103720' and abs(x['period_days']-5.435125)<.05]
    assessment={'decision':'HOLD: research checkpoint; do not use these scores to confirm a planet','fixed_protocol_kept':True,
                'fresh_cadence_null_false_positive_fraction':r['models']['fusion']['test']['false_positive_fraction'],
                'nominal_calibration_target':.05,
                'correction':'Initial underdetermined tracks and missing wrong-period negative labels repaired under a frozen amendment; initial run preserved.',
                'rank_check':rank,'shuffled_control':{'frozen_one_sided_pass':r['shuffled_control_pass'],'auc':auc,'inverted_auc':1-auc,'distance_from_chance':abs(auc-.5),
                  'scope':'One shuffled training replicate with true tuning-label checkpoint selection. This is a diagnostic, not an exchangeable permutation test or proof of no leakage.'},
                'known_alias_scores':alias,'scope':'All learning labels derive from synthetic velocities and indicators on real cadence/error inputs. No real noncatalogued negative labels; no independent stellar-population calibration.',
                'initial_run':'All initial scores, failures, arrays, weights and code remain under initial_run; the changed classification task makes initial and corrected AUCs noncomparable.'}
    (p/'validation_assessment.json').write_text(json.dumps(assessment,indent=2)+'\n');(p/'results.json').write_text(json.dumps(r,indent=2)+'\n')
    by=[]
    for (model,split,family),sub in cases.groupby(['model','split','family']):
        null=sub[~sub.injected];pos=sub[sub.injected]
        by.append({'model':model,'split':split,'family':family,'null_series':len(null),'false_positive_series':int(null.any_accepted.sum()),
                   'injected_series':len(pos),'recovered_series':int(pos.recovered.sum()),'wrong_frequency_series':int(pos.wrong_frequency_accepted.sum())})
    pd.DataFrame(by).to_csv(p/'family_metrics.csv',index=False)
    test=r['models']['fusion']['test'];base=r['models']['logistic']['test'];sham=r['models']['shuffled_fusion']['test']
    lines=[]
    for name,label in [('fusion','Five-member neural fusion'),('logistic','Logistic scalar baseline'),('shuffled_fusion','Shuffled-label neural control')]:
        m=r['models'][name]['test'];lines.append(f"| {label} | {m['candidate_roc_auc']:.4f} | {m['false_positive_series']}/{m['null_series']} ({pct(m['false_positive_fraction'])}) | {m['recovered_series']}/{m['injected_series']} ({pct(m['recovery_fraction'])}) | {m['injected_series_wrong_frequency_accepted']}/{m['injected_series']} ({pct(m['injected_series_wrong_frequency_fraction'])}) |")
    table='\n'.join(lines)
    text=f'''# Wobble-OLP 3.5: corrected neural vetter research checkpoint

Adrian Dunkley. 6 December 2026, Jamaica. Status: **REVISE**. This is a simulation study and a retrospective real-data diagnostic, not a planet discovery or a validated detector.

## Result and decision

The original five-member CNN/GRU fusion architecture was trained afresh with corrected nested OLP features. The fixed amended run produced {r['n_series']:,} simulated series and {r['n_candidate_rows']:,} selected candidate rows. Six newly selected cadence groups were held out from this fit. Their results are below; all numerical entries come from [results.json](results.json), with per-series decisions in [series_metrics.csv](series_metrics.csv).

The nominal 5% calibration target did not carry over: the neural model accepted at least one peak in {test['false_positive_series']} of {test['null_series']} planet-free test series, or {pct(test['false_positive_fraction'])}. The shuffled-label control also failed its frozen AUC criterion. The corrected implementation is retained as a research checkpoint; it is not approved for planet confirmation.

| Model | Candidate ROC-AUC | Null series with any acceptance | Injected series with true-period recovery | Injected series with a wrong-period acceptance |
|---|---:|---:|---:|---:|
{table}

The last two columns can overlap: a model can accept both the true period and an alias in one injected series. Candidate AUC evaluates every selected peak under the amended labelling rule. Series-level false positives and recovery answer different questions and must not be substituted for that AUC.

The neural threshold was {r['models']['fusion']['threshold']:.8f}. Each model's threshold was fixed from the four calibration stars using the 95th percentile, with the higher-quantile rule, of the maximum score in each simulated planet-free series. Acceptance requires a strictly larger score. No test outcomes selected thresholds, architecture or training settings. Six-group bootstrap intervals are descriptive and cannot establish population-wide false-positive control.

The shuffled training replicate had AUC {auc:.4f}; reversing its score gives {1-auc:.4f}. The saved one-sided boolean preserves the frozen criterion. It is not evidence that a chance-level or leakage control passed. Its checkpoint selection used true tuning labels, as declared before execution, so it is not an exchangeable permutation-test replicate.

## What was repaired, and what was preserved

The initial run fitted all nuisance columns separately inside short amplitude-track segments. Those segments could not identify the requested coefficients and uncertainties. The amended extractor fits a single global nuisance design jointly with every segment's cosine and sine columns. It projects out that nuisance design, checks the residualised rank, and requires positive residual degrees of freedom. Invalid tracks are masked. On this corrected run, {rank['valid_tracks']:,} of {rank['candidates']:,} tracks passed those checks and {rank['masked_tracks']:,} were masked. [joint_track_check.json](joint_track_check.json) records known-coefficient recovery and a deliberate rank-failure check; an independent audit also compared the calculation with direct joint weighted least squares.

The initial learning task discarded wrong-period peaks from planet-injected series. That omission prevented its AUC from testing alias rejection. In this amended run, every selected peak is labelled: one only when its period lies within 2% of the injected planet period, otherwise zero. The output separately counts injected series with wrong-frequency acceptance, both correct and wrong accepted, and only a wrong frequency accepted.

The entire initial run remains in [initial_run](initial_run), including the failed rank audit, very high score for the HD103720 alias, sham-control result, code, data arrays and weights. No initial result was erased. Because the labelling task changed, the initial and amended candidate AUCs are not directly comparable.

## Data roles and simulator

The source cadences and formal errors come from the separate raw HARPS reconstruction. Training does not use their observed velocities. All indicator trajectories, activity, noise and planets used for learning are generated by the saved simulator. Real noncatalogued stars are never assumed planet-free.

The split comprises 14 training stars, three tuning stars, four calibration stars, six retrospective regression stars, and six fresh cadence groups: {', '.join(cfg['splits']['test'])}. The original six test stars became regression checks after their initial results were inspected. The fresh groups were selected from previously opened project cohorts by a fixed name hash before their simulated outcomes were generated. They are new to this model's fit; they are not a reserved fourth astrophysical pool. [protocol.json](protocol.json) records every name, the hash-selection salt, seeds and amended rules.

All training and calibration cadences were capped at 90 nights. The six fresh validation cadences contain 41, 42, 54, 86, 88 and 90 nights. This is a shift in sampling density. It may contribute to the calibration failure, but this run does not isolate its causal effect.

Each star supplies at most 90 nights chosen by evenly spaced chronological ranks. Six simulated activity templates per star cover white-noise, quasi-periodic and persistent-periodic families. Each template produces six planet-free and six single-planet series. Planet periods range from 2.5 days to the smaller of 1,500 days and half the observing baseline; design signal-to-noise ranges from 3 to 60. Half the orbits are circular; the others draw eccentricity uniformly from zero to 0.7. These are modelling assumptions, not measured stellar-population distributions.

The scanner selects one peak per band, using corrected nested OLP below 200 days and GLS at longer periods, then retains the two strongest band peaks. It refits the nested smoother on every altered outcome. Candidate selection never receives the injected period. The truth label is applied only afterwards. Recovery includes injected series whose true period was never selected, so missed candidates remain in its denominator.

## Architecture, features and safe replay

The recovered original source defines SpecNet, PhaseNet, TrackNet, ScalNet and their 32-dimensional fusion layer. The five-member layer architecture, original augmentation, 45-epoch training recipe and tuning-loss checkpoint rule are retained. The scalar feature meanings and spectral scaling were rebuilt: the former nominal analytic false-alarm feature is not used as a valid probability. Spectral views contain raw periodogram powers, and [feature_schema.json](feature_schema.json) defines all 20 scalar inputs. Preprocessing moments are fitted on training stars only.

The original code archive came from the author's existing Drive file, [W1_OLP_code_v3_2026-12-06.zip](https://drive.google.com/file/d/1uXUIZN-3s8FvgXyef1VirchE3fqZeUNW/view). Its SHA-256 is `75b333659775a8fd68fadf818273f67fad2c0a33d238463eb28a82087be324ed`. [network.py](network.py) retains the recovered architecture; no historical pickle checkpoint is loaded. New model parameters use [weights_safe.npz](weights_safe.npz), loaded with `allow_pickle=False`. [safe_reload_check.json](safe_reload_check.json) verifies replay, and the independent audit checks all five members against saved predictions.

The large generated candidate views and replay inputs are kept in the research package, outside the Git index. `candidate_views.npz` contains the exact arrays used in this run. `replay_inputs.zip` contains per-star times, formal errors, era indicators, simulated indicators and outcome arrays. The same files for the initial run remain under `initial_run`. Numerical tables, source, weights and manifests are retained in Git.

## Limits and reproduction

[real_target_scores.json](real_target_scores.json) contains automatic scores for GJ798 and HD103720. [requested_period_scores.json](requested_period_scores.json) gives post hoc local evaluations near the previously discussed periods. These scores are simulator-trained rankings, not planet probabilities. The calibration result for automatic two-peak selection does not apply to a separately requested frequency. Even a large score cannot establish an independent orbit or reject sampling leakage.

The simulator uses only a few activity families and one planet per positive series. It does not establish accuracy for unseen stellar activity, multi-planet interactions, eccentric search completeness, instrumental systematics, or independent observatories. Conditional track errors assume the working diagonal weights after a learned transformation; they are not complete correlated-noise uncertainties. Alias errors, calibration failures and reverse discrimination by a sham model remain reasons to withhold scientific deployment.

From this directory, install the pinned scientific packages in [requirements.txt](requirements.txt); install the CPU PyTorch build from its official wheel index. Run the HARPS preparation first, then execute:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python train_vetter.py all --cadence-dir PATH_TO_PREPARED_FULL --work PATH_TO_NEURAL_WORK --workers 2
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python score_requested_periods.py --cadence-dir PATH_TO_PREPARED_FULL
python assess_run.py
```

The executed environment was Python {r['versions']['python']}, NumPy {r['versions']['numpy']}, SciPy {r['versions']['scipy']}, pandas {r['versions']['pandas']}, scikit-learn {r['versions']['sklearn']} and PyTorch {r['versions']['torch']}. [run.log](run.log), [generation_report.json](generation_report.json) and hashes retain the local execution record. Local hashes show the saved configuration and bytes; they do not independently notarise a preregistration time.

AI assistance: ChatGPT assisted source recovery, coding, experiment execution, audit and documentation. Adrian Dunkley remains responsible for reviewing the scientific claims.
'''
    (p/'README.md').write_text(text)
    print(json.dumps({'fusion_test':test,'logistic_test':base,'shuffled_test':sham,'track':rank},indent=2))

if __name__=='__main__':main()
