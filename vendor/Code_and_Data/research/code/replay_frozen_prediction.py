





from pathlib import Path
import argparse, csv, hashlib, json, platform, sys, time
from datetime import datetime, timezone
import numpy as np

W=Path(__file__).resolve().parents[1]
G=['Edge','Nseg','Db_mm','Eta']
B=['LBCatalogueMargin','LBContinuousMargin','OtherLBShareDifference','LogCatalogueInflationMean']
V=['GravityBendingMean','GravityBendingDifference','CompressionEulerMean','CompressionEulerDifference']
SETS={'geometry':G,'lowerbound':B,'geometry_lowerbound':G+B,'geometry_lowerbound_gravity_stability':G+B+V}

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def yes(x): return str(x).lower() in {'1','true'}
def number(r,k): return float(r[k])
def values(rr,key): return np.array([number(r,key) for r in rr])
def basis(Z,kind):
    D=np.column_stack([np.ones(len(Z)),Z])
    if kind=='quadratic':
        D=np.column_stack([D]+[Z[:,i]*Z[:,j] for i in range(Z.shape[1]) for j in range(i,Z.shape[1])])
    elif kind!='linear': raise ValueError(kind)
    return D
def group_weights(families):
    counts={f:sum(families==f) for f in set(families)}
    w=np.array([1/counts[f] for f in families]); return w/w.sum()
def training_fold_reconstruction(X,y,families,lam,kind):

    w=group_weights(families); mu=np.sum(X*w[:,None],axis=0)
    scale=np.sqrt(np.sum((X-mu)**2*w[:,None],axis=0)); scale[scale<1e-12]=1
    D=basis((X-mu)/scale,kind); penalty=lam*np.eye(D.shape[1]); penalty[0,0]=0
    beta=np.linalg.solve(D.T@(D*w[:,None])+penalty,D.T@(y*w))
    return mu,scale,beta
def apply_arrays(mu,scale,beta,kind,X): return basis((X-mu)/scale,kind)@beta

def run(data,out):
    started=time.perf_counter(); out.mkdir(parents=True,exist_ok=True); reads={}; checks=[]
    def read(rel):
        p=data/rel; reads[rel]=sha(p)
        with p.open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
    def js(rel):
        p=data/rel; reads[rel]=sha(p); return json.loads(p.read_text(encoding='utf-8-sig'))
    def check(name,ok,detail=''):
        checks.append(dict(Check=name,Pass=bool(ok),Detail=detail))
        if not ok: raise AssertionError(name+': '+str(detail))
    def write(name,rr):
        with (out/name).open('w',encoding='utf-8-sig',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(rr[0])); writer.writeheader(); writer.writerows(rr)
    manifest=js('provenance_manifest.json')
    for r in manifest['Files']:
        p=data/r['RelativePath']
        check('package_input_sha_'+r['RelativePath'],p.is_file() and p.stat().st_size==r['Bytes'] and sha(p)==r['SHA256'])
        reads[r['RelativePath']]=r['SHA256']
    check('actual_weight_export_sha',sha(data/'frozen_weights.json')==manifest['FrozenWeightJSONSHA256'])
    weights=js('frozen_weights.json'); lock=js('config/formal_lock.json')
    check('package_native_model_sha',sha(data/weights['OriginalMATRelativePath'])==weights['PackageMATFileSHA256'])
    lockhash=(data/'results/prediction_training_initial/model_lock_sha256.txt').read_text().strip()
    check('model_payload_sha',lockhash==weights['OriginalModelPayloadSHA256'])
    train_dir='results/prediction_training_initial/'
    T=read(train_dir+'training_pair_table.csv'); M=read(train_dir+'training_manifest.csv')
    CV=read(train_dir+'cv_tuning_scores.csv'); PA=read(train_dir+'fold_scaling.csv'); OOF=read(train_dir+'selected_tuning_oof.csv')
    source_manifest=read(train_dir+'prediction_source_manifest.csv')
    for r in source_manifest: check('prediction_source_'+r['SourceFile'],sha(W/'engine/analysis/vendor/reference_engine/code/prediction'/r['SourceFile'])==r['PackageSHA256'])
    source_json=json.dumps([{'SourceFile':r['SourceFile'],'SHA256':r['SHA256']} for r in source_manifest],separators=(',',':'),ensure_ascii=False)
    source_hash=hashlib.sha256(source_json.encode()).hexdigest()
    check('archived_prediction_source_signature_consistency',source_hash==lock['PredictionSourceSignature']==weights['LockedInputHashes']['PredictionSourceSHA256'])
    for field,name in [('TrainingPairTableFileSHA256','training_pair_table.csv'),('TrainingManifestSHA256','training_manifest.csv'),('TuningScoresSHA256','cv_tuning_scores.csv')]:
        check('actual_model_input_sha_'+field,weights['PackageInputHashes'][field]==sha(data/train_dir/name))
    check('training_cohort',len(T)==len(M)==12 and len({r['FamilyID'] for r in T})==12)
    check('training_only_qualified',all(r['Split']=='development' and yes(r['UsedForTraining']) and yes(r['TargetTrusted']) for r in M))
    check('training_budget_context',all(number(r,'TargetBudgetCalls')==192 and r['TargetContextID']==lock['TrainingContextID'] for r in T))
    check('frozen_candidate_grid',lock['PredictionOptions']['Bases']==['linear','quadratic'] and lock['PredictionOptions']['Lambdas']==[.1,1,10,100] and lock['PredictionOptions']['Folds']==5)
    by_manifest={r['PairID']:r for r in M}; fold=np.array([int(by_manifest[r['PairID']]['CVFold']) for r in T])
    families=np.array([r['FamilyID'] for r in T]); y=values(T,'ObservedMargin'); all_families=sorted(set(families))
    check('deterministic_whole_family_folds',all(fold[i]==1+all_families.index(families[i])%5 for i in range(len(T))))
    check('finite_training_labels',np.isfinite(y).all())
    check('stored_cv_shape',len(CV)==32 and len({(r['Model'],r['Candidate']) for r in CV})==32 and len(PA)==160 and len({(r['Model'],r['Candidate'],r['Fold']) for r in PA})==160)
    cv_records=[]; fold_records=[]; selected_records=[]; oof_records=[]

    for name,cols in SETS.items():
        X=np.column_stack([values(T,c) for c in cols]); check('finite_training_'+name,np.isfinite(X).all())
        fitted=next(m for m in weights['Models'] if m['Name']==name)
        check('actual_feature_order_'+name,fitted['Columns']==cols)
        cv_rows=[r for r in CV if r['Model']==name]; cv_rows.sort(key=lambda r:int(r['Candidate']))
        check('candidate_indices_'+name,[int(r['Candidate']) for r in cv_rows]==list(range(1,9)))
        candidates=[]
        for idx,old in enumerate(cv_rows,1):
            kind=lock['PredictionOptions']['Bases'][(idx-1)//4]; lam=lock['PredictionOptions']['Lambdas'][(idx-1)%4]
            check('candidate_definition_'+name+'_'+str(idx),old['Basis']==kind and number(old,'Lambda')==lam)
            pred=np.empty(len(T))
            for f in range(1,6):
                tr=fold!=f; te=~tr
                mu,scale,beta=training_fold_reconstruction(X[tr],y[tr],families[tr],lam,kind)
                pred[te]=apply_arrays(mu,scale,beta,kind,X[te])
                a=next(r for r in PA if r['Model']==name and int(r['Candidate'])==idx and int(r['Fold'])==f)
                tm=set(a['TrainFamilies'].split(';'))==set(families[tr]); hm=set(a['HeldoutFamilies'].split(';'))==set(families[te])
                me=float(np.max(np.abs(mu-np.array(json.loads(a['TrainMean'])))))
                se=float(np.max(np.abs(scale-np.array(json.loads(a['TrainScale'])))))
                ok=tm and hm and not set(families[tr])&set(families[te]) and int(a['TrainingRows'])==int(tr.sum()) and int(a['HeldoutRows'])==int(te.sum()) and max(me,se)<=1e-9
                check(f'fold_{name}_{idx}_{f}',ok)
                fold_records.append(dict(Model=name,Candidate=idx,Fold=f,TrainingFamiliesMatch=tm,HeldoutFamiliesMatch=hm,MaximumMeanError=me,MaximumScaleError=se,TrainingOnlyCoefficientReconstruction=True,Pass=ok))
            score=float(np.sum(group_weights(families)*np.abs(pred-y))); difference=abs(score-number(old,'TuningFamilyMAE'))
            check(f'cv_score_{name}_{idx}',np.isfinite(score) and difference<=1e-10)
            cv_records.append(dict(Model=name,Candidate=idx,Basis=kind,Lambda=lam,OriginalMAE=number(old,'TuningFamilyMAE'),ReconstructedMAE=score,AbsoluteDifference=difference,Scope='training-only arithmetic reconstruction'))
            candidates.append((score,pred))
        best=min(range(8),key=lambda i:candidates[i][0]); recorded_best=min(cv_rows,key=lambda r:(number(r,'TuningFamilyMAE'),int(r['Candidate'])))
        check('unchanged_selected_candidate_'+name,best+1==int(recorded_best['Candidate'])==fitted['SelectedCandidate'])
        check('actual_selected_model_metadata_'+name,fitted['Basis']==recorded_best['Basis'] and fitted['Fit']['Lambda']==number(recorded_best,'Lambda') and fitted['Fit']['TrainingRowCount']==12)
        for i,t in enumerate(T):
            old=number(next(r for r in OOF if r['PairID']==t['PairID']),'OOF_'+name)
            delta=abs(candidates[best][1][i]-old); check('selected_oof_'+name+'_'+t['PairID'],delta<=1e-10)
            oof_records.append(dict(Model=name,PairID=t['PairID'],RecordedSelectedOOF=old,ReconstructedSelectedOOF=float(candidates[best][1][i]),AbsoluteDifference=delta))
        wm=group_weights(families); mu=np.sum(X*wm[:,None],axis=0); scale=np.sqrt(np.sum((X-mu)**2*wm[:,None],axis=0)); scale[scale<1e-12]=1
        check('actual_final_preprocessing_'+name,np.max(np.abs(mu-np.array(fitted['Fit']['Mean'])))<=1e-9 and np.max(np.abs(scale-np.array(fitted['Fit']['Scale'])))<=1e-9)
        selected_records.append(dict(Model=name,SelectedCandidate=best+1,Basis=fitted['Basis'],Lambda=fitted['Fit']['Lambda'],TrainingRows=12,ActualStoredCoefficients=len(fitted['Fit']['Beta']),FinalModelRefitted=False,ReconstructedTuningMAE=candidates[best][0]))

    P=read('results/confirmation_predictions_initial/pair_inputs.csv'); PR=read('results/confirmation_predictions_initial/predictions.csv')
    check('confirmation_unique',len(P)==len({r['FamilyID'] for r in P})==40 and len(PR)==len({(r['PairID'],r['Model']) for r in PR})==160)
    check('disjoint_families',not set(families)&{r['FamilyID'] for r in P})
    no_target_cols=['BestVerifiedMassA_kg','BestVerifiedMassB_kg','ObservedMargin','StartSpreadA','StartSpreadB','SearchDispersionMarginLow','SearchDispersionMarginHigh']
    check('response_free_prediction_features',all(r['Split']=='confirmatory' and r['TargetStatusA']==r['TargetStatusB']=='target-not-provided' and not yes(r['TargetTrusted']) and all(np.isnan(number(r,c)) for c in no_target_cols) for r in P))
    check('frozen_prediction_model_hash',all(r['ModelSHA256']==lockhash for r in PR))
    check('no_cross_split_neighbour',all(not(number(a,'Edge')==number(b,'Edge') and abs(number(a,'Db_mm')-number(b,'Db_mm'))<=2000 and abs(number(a,'Nseg')-number(b,'Nseg'))<=1) for a in T for b in P))
    pred_records=[]; replay={}
    for m in weights['Models']:
        name=m['Name']; fit=m['Fit']; X=np.column_stack([values(P,c) for c in m['Columns']])
        check('finite_confirmation_features_'+name,np.isfinite(X).all())
        p=apply_arrays(np.array(fit['Mean']),np.array(fit['Scale']),np.array(fit['Beta']),m['Basis'],X)
        check('finite_frozen_predictions_'+name,np.isfinite(p).all())
        for i,r in enumerate(P):
            old=number(next(q for q in PR if q['PairID']==r['PairID'] and q['Model']==name),'PredictedMargin')
            difference=abs(float(p[i])-old); check('direct_frozen_prediction_'+name+'_'+r['PairID'],difference<=1e-10)
            replay[(name,r['PairID'])]=float(p[i])
            pred_records.append(dict(Model=name,PairID=r['PairID'],FamilyID=r['FamilyID'],OriginalPrediction=old,FrozenWeightReplay=float(p[i]),AbsoluteDifference=difference,FinalModelRefitted=False))

    E=read('results/confirmation_evaluation/evaluation_detail.csv'); EM=read('results/confirmation_evaluation/evaluation_metrics.csv')
    Cmp=read('results/confirmatory_initial/case_comparison.csv'); J=read('results/confirmatory_initial/search_summary.csv')
    check('terminal_search_shape',len(J)==len({r['JobID'] for r in J})==len({(r['CaseID'],r['StartType']) for r in J})==240 and len(Cmp)==len({r['CaseID'] for r in Cmp})==80)
    check('search_budget_and_terminal',all(number(r,'BudgetCalls')==192 and number(r,'SearchCalls')<=192 and yes(r['Terminal']) for r in J))
    check('evaluation_common_cohort',len(E)==len({(r['Model'],r['PairID']) for r in E})==160 and all(yes(r['PrimaryScorable']) for r in E))
    target_by={}; target_records=[]
    for r in P:
        masses=[]
        for case in [r['CaseID_A'],r['CaseID_B']]:
            jj=[q for q in J if q['CaseID']==case]; good=[number(q,'Mass_kg') for q in jj if yes(q['FineFeasible'])]
            check('three_starts_'+case,len(jj)==3 and bool(good))
            m=min(good); cc=next(q for q in Cmp if q['CaseID']==case)
            check('verified_best_mass_'+case,abs(m-number(cc,'BestMass_kg'))<=1e-7)
            masses.append(m)
        target=2*(masses[0]-masses[1])/(masses[0]+masses[1]); old=[number(q,'ObservedMargin') for q in E if q['PairID']==r['PairID']]
        err=max(abs(target-x) for x in old); check('frozen_target_'+r['PairID'],len(old)==4 and err<=1e-12)
        target_by[r['PairID']]=target
        target_records.append(dict(PairID=r['PairID'],FamilyID=r['FamilyID'],BestMassA_kg=masses[0],BestMassB_kg=masses[1],ReconstructedMargin=target,MaximumRecordedMarginDifference=err))
    metrics=[]
    for name in SETS:
        mae=float(np.mean([abs(replay[(name,r['PairID'])]-target_by[r['PairID']]) for r in P]))
        old=number(next(r for r in EM if r['Model']==name),'PrimaryFamilyMAE')
        check('evaluation_MAE_'+name,abs(mae-old)<=1e-12)
        check('evaluation_prediction_identity_'+name,all(abs(number(r,'PredictedMargin')-replay[(name,r['PairID'])])<=1e-10 for r in E if r['Model']==name))
        metrics.append(dict(Model=name,Families=40,OriginalMAE=old,FrozenWeightReplayMAE=mae,AbsoluteDifference=abs(mae-old)))
    rule=lock['PredictionRule']; md={r['Model']:r['FrozenWeightReplayMAE'] for r in metrics}; primary=md[rule['PrimaryModel']]
    improvements={name:(md[name]-primary)/md[name] if md[name]>0 else (0. if primary==0 else -float('inf')) for name in rule['Comparators']}
    verdict=dict(ScoredFamilies=40,MinimumScoredFamilies=rule['MinimumScoredFamilies'],ScoredFamiliesPass=40>=rule['MinimumScoredFamilies'],
      PrimaryMAE=primary,MaximumMAE=rule['MaximumMAE'],AbsoluteMAEPass=primary<=rule['MaximumMAE'],
      MinimumRelativeMAEReduction=rule['MinimumRelativeMAEReduction'],RelativeMAEReductions=improvements,
      RelativeMAEReductionPass=all(x>=rule['MinimumRelativeMAEReduction'] for x in improvements.values()))
    verdict['JointPredictionSupport']=verdict['ScoredFamiliesPass'] and verdict['AbsoluteMAEPass'] and verdict['RelativeMAEReductionPass']
    for rel,h in reads.items(): check('unchanged_'+rel,sha(data/rel)==h)
    outputs={'frozen_weight_prediction_replay.csv':pred_records,'training_only_cv_reconstruction.csv':cv_records,
      'fold_preprocessing_reconstruction.csv':fold_records,'selected_oof_reconstruction.csv':oof_records,
      'actual_selected_models.csv':selected_records,'evaluation_metric_replay.csv':metrics,'target_arithmetic_replay.csv':target_records,'checks.csv':checks}
    for file,rr in outputs.items(): write(file,rr)
    result=dict(Schema='frozen-prediction-replay',Pass=True,CreatedUTC=datetime.now(timezone.utc).isoformat(),
      Runtime=dict(Python=sys.version,NumPy=np.__version__,Platform=platform.platform(),ElapsedSeconds=time.perf_counter()-started),
      TrainingFamilies=12,ConfirmationFamilies=40,SearchCases=80,SearchStarts=240,
      ActualFrozenWeightPredictionsReplayed=len(pred_records),TrainingOnlyCVScoresReconstructed=len(cv_records),
      TrainingOnlyFoldCoefficientReconstructions=len(fold_records),SelectedOOFValuesReconstructed=len(oof_records),
      FinalModelRefits=0,ConfirmationFits=0,NewHyperparameters=0,FiniteElementCalls=0,
      MaximumFrozenPredictionDifference=max(r['AbsoluteDifference'] for r in pred_records),
      MaximumCVScoreDifference=max(r['AbsoluteDifference'] for r in cv_records),
      MaximumFoldMeanDifference=max(r['MaximumMeanError'] for r in fold_records),
      MaximumFoldScaleDifference=max(r['MaximumScaleError'] for r in fold_records),
      MaximumEvaluationMAEDifference=max(r['AbsoluteDifference'] for r in metrics),PredictionRuleVerdict=verdict,
      Tolerances=dict(PredictionAndCVAbsolute=1e-10,PreprocessingAbsolute=1e-9,MAEAndTargetAbsolute=1e-12),
      AllFrozenInputsUnchanged=True,ChecksPassed=len(checks),
      SourceSHA256=sha(Path(__file__)),FrozenEvidenceManifestSHA256=sha(data/'provenance_manifest.json'),FrozenWeightsSHA256=sha(data/'frozen_weights.json'),
      OutputSHA256={file:sha(out/file) for file in outputs},
      Scope='160 fixed predictions and 32 ridge candidates in five folds. Each fit uses its own training families for scaling.')
    (out/'replay_summary.json').write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    print(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False))
    return result

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--data-root',type=Path,default=W.parents[2]/'inputs/inherited_prediction')
    ap.add_argument('--output-dir',type=Path,default=Path(__import__('tempfile').mkdtemp(prefix='prediction_')))
    a=ap.parse_args(); data=a.data_root.resolve(); out=a.output_dir.resolve()
    if data==out or data in out.parents: raise ValueError('Output must be outside immutable frozen input directory')
    try: run(data,out)
    except Exception as ex:
        out.mkdir(parents=True,exist_ok=True)
        failure=json.dumps(dict(Pass=False,Exception=type(ex).__name__,Message=str(ex),SourceSHA256=sha(Path(__file__))),indent=2)
        (out/'replay_failure.json').write_text(failure,encoding='utf-8')
        (out/'replay_summary.json').write_text(failure,encoding='utf-8')
        raise

if __name__=='__main__': main()
