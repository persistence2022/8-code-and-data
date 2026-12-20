function P=pred_build_pairs(caseInputs,referenceFeatures,searchSummary,options)


o=pred_options(options);C=pred_read_table(caseInputs);
required={'CaseID','FamilyID','Split','Topology','Edge','Nseg','Db_mm','Eta'};
assert(all(ismember(required,C.Properties.VariableNames)),'Prediction:CaseSchema','Case-input columns missing.');
if o.Purpose=="training"
 allowed="development";if o.AllowPilotTraining,allowed=[allowed "pilot"];end
 assert(all(ismember(C.Split,allowed)),'Prediction:ConfirmatoryTraining','Training inputs contain a forbidden split.');
end
if o.Purpose=="prediction"
 assert(isempty(searchSummary),'Prediction:PredictionResponse','Prediction assembly must not receive search outcomes.');
end
F=pred_read_table(referenceFeatures);
if isempty(searchSummary),S=table();else,S=pred_read_table(searchSummary);end
if o.Purpose=="training"
 if ismember('Split',F.Properties.VariableNames),assert(all(ismember(F.Split,allowed)),'Prediction:FeatureSplit','Forbidden feature split.');end
 if ~isempty(S),assert(ismember('Split',S.Properties.VariableNames)&&all(ismember(S.Split,allowed)),'Prediction:TargetSplit','Forbidden search split.');end
end
inputSHA=pred_sha256(jsonencode(table2struct(C),ConvertInfAndNaN=false));featureSHA=pred_sha256(jsonencode(table2struct(F),ConvertInfAndNaN=false));searchSHA=pred_sha256(jsonencode(table2struct(S),ConvertInfAndNaN=false));
C=C(ismember(C.Topology,o.TopologyPair),:);pred_validate_families(C);
assert(numel(unique(C.CaseID))==height(C),'Prediction:CaseDuplicate','Case IDs must be unique.');
families=unique(C.FamilyID);
for i=1:numel(families)
 D=C(C.FamilyID==families(i),:);
 assert(height(unique(D(:,{'Edge','Nseg','Db_mm','Split'})))==1,'Prediction:FamilyDefinition', ...
  'A family must have one Edge/Nseg/Db and one split across all Eta/topologies.');
end
K=unique(C(:,{'FamilyID','Split','Edge','Nseg','Db_mm','Eta'}),'rows');
K=sortrows(K,{'FamilyID','Eta'});rows=cell(height(K),1);
for i=1:height(K)
 k=K(i,:);hit=C.FamilyID==k.FamilyID & C.Edge==k.Edge & C.Nseg==k.Nseg & C.Db_mm==k.Db_mm & C.Eta==k.Eta;
 ca=C(hit&C.Topology==o.TopologyPair(1),:);cb=C(hit&C.Topology==o.TopologyPair(2),:);
 assert(height(ca)<=1&&height(cb)<=1,'Prediction:DuplicatePair','Multiple cases occupy one pair slot.');
 a=assessCase(ca,S,o);b=assessCase(cb,S,o);
 row=k;row.PairID=k.FamilyID+"_eta"+string(k.Eta)+"_T"+string(o.TopologyPair(1))+"minusT"+string(o.TopologyPair(2));
 row.TopologyA=o.TopologyPair(1);row.TopologyB=o.TopologyPair(2);
 row.CaseID_A=a.CaseID;row.CaseID_B=b.CaseID;
 row.TargetStatusA=a.Status;row.TargetStatusB=b.Status;
 row.BestVerifiedMassA_kg=a.Mass;row.BestVerifiedMassB_kg=b.Mass;
 row.FeasibleStartsA=a.FeasibleStarts;row.FeasibleStartsB=b.FeasibleStarts;
 row.StartSpreadA=a.Spread;row.StartSpreadB=b.Spread;
 row.ObservedMargin=NaN;row.TargetTrusted=a.Qualified&&b.Qualified;
 row.TargetKind="best-verified-observed-within-declared-budget";
 row.SearchDispersionMarginLow=NaN;row.SearchDispersionMarginHigh=NaN;
 if isfinite(a.Mass)&&isfinite(b.Mass)
  row.ObservedMargin=margin(a.Mass,b.Mass);
  row.SearchDispersionMarginLow=margin(a.Mass,b.MaximumMass);
  row.SearchDispersionMarginHigh=margin(a.MaximumMass,b.Mass);
 end
 if row.TargetTrusted,row.TargetStatus="finite-budget-qualified";
 else,row.TargetStatus="A:"+a.Status+"; B:"+b.Status;end
 va=features(a.CaseID,F,ca);vb=features(b.CaseID,F,cb);
 row.LBCatalogueMargin=margin(va(1),vb(1));row.LBContinuousMargin=margin(va(2),vb(2));
 row.OtherLBShareDifference=va(3)-vb(3);
 row.LogCatalogueInflationMean=NaN;
 if all(isfinite([va(1:2) vb(1:2)]))&&all([va(1:2) vb(1:2)]>0)
  row.LogCatalogueInflationMean=.5*(log(va(1)/va(2))+log(vb(1)/vb(2)));
 end
 row.GravityBendingMean=.5*(va(4)+vb(4));row.GravityBendingDifference=va(4)-vb(4);
 row.CompressionEulerMean=.5*(va(5)+vb(5));row.CompressionEulerDifference=va(5)-vb(5);
 row.GeometryAvailable=all(isfinite(row{1,{'Edge','Nseg','Db_mm','Eta'}}));
 row.LowerboundAvailable=all(isfinite(row{1,{'LBCatalogueMargin','LBContinuousMargin','OtherLBShareDifference','LogCatalogueInflationMean'}}));
 row.GravityStabilityAvailable=all(isfinite(row{1,{'GravityBendingMean','GravityBendingDifference','CompressionEulerMean','CompressionEulerDifference'}}));
 row.TargetContextID=o.TrainingContextID;row.TargetBudgetCalls=o.ExpectedBudgetCalls;
 row.InputCasesSHA256=string(inputSHA);row.ReferenceFeaturesSHA256=string(featureSHA);row.SearchSummarySHA256=string(searchSHA);
 row.FeatureEnvelopeSeconds=va(6)+vb(6);row.FeatureDiagnosticSeconds=va(7)+vb(7);
 row.MechanicalFeatureStatus="available";
 if ~row.LowerboundAvailable||~row.GravityStabilityAvailable,row.MechanicalFeatureStatus="missing-or-nonfinite-declared-reference-features";end
 rows{i}=row;
end
if isempty(rows),P=table();else,P=vertcat(rows{:});end
end
function a=assessCase(C,S,o)
a=struct('CaseID',"",'Status',"missing-case-input",'Mass',NaN,'MaximumMass',NaN, ...
 'FeasibleStarts',0,'Spread',NaN,'Qualified',false);
if isempty(C),return;end
a.CaseID=C.CaseID;
if isempty(S),a.Status="target-not-provided";return;end
required={'CaseID','FamilyID','Split','Topology','Edge','Nseg','Db_mm','Eta','StartType','BudgetCalls','Terminal','FineFeasible','Mass_kg','JobStatus','CostComplete'};
assert(all(ismember(required,S.Properties.VariableNames)),'Prediction:SearchSchema','Search summary columns missing.');
R=S(S.CaseID==a.CaseID,:);a.Status="missing-search-record";
if isempty(R),return;end
if any(string(R.FamilyID)~=C.FamilyID|string(R.Split)~=C.Split|R.Topology~=C.Topology|R.Edge~=C.Edge|R.Nseg~=C.Nseg|R.Db_mm~=C.Db_mm|R.Eta~=C.Eta)
 a.Status="case-input-context-mismatch";return;
end
start=string(R.StartType);
assert(numel(unique(start))==height(R),'Prediction:DuplicateStart','Duplicate case/start target rows.');
if height(R)~=numel(o.RequiredStarts)||~all(ismember(o.RequiredStarts,start))
 a.Status="incomplete-or-unexpected-start-set";return;
end
if any(R.BudgetCalls~=o.ExpectedBudgetCalls),a.Status="budget-context-mismatch";return;end
if ~all(truth(R.Terminal)),a.Status="nonterminal-search";return;end
valid=truth(R.FineFeasible)&isfinite(R.Mass_kg)&R.Mass_kg>0 & string(R.JobStatus)=="verified-feasible";
a.FeasibleStarts=sum(valid);
if any(valid)
 a.Mass=min(R.Mass_kg(valid));a.MaximumMass=max(R.Mass_kg(valid));a.Spread=(a.MaximumMass-a.Mass)/a.Mass;
end
if any(contains(string(R.JobStatus),"failure")|contains(string(R.JobStatus),"error"))
 a.Status="search-or-checks-failure";return;
end
if ~all(truth(R.CostComplete)),a.Status="unknown-search-cost-context";return;end
if ~ismember('SourceStable',R.Properties.VariableNames)
 a.Status="source-stability-unverified";return;
elseif ~all(truth(R.SourceStable))
 a.Status="source-unstable-or-unverified";return;
end
if ~any(valid),a.Status="unresolved-no-verified-feasible-observation";return;end
if a.FeasibleStarts<o.MinimumFeasibleStarts,a.Status="insufficient-feasible-starts";return;end
if a.Spread>o.MaximumStartRelativeSpread,a.Status="start-disagreement-exceeds-locked-rule";return;end
a.Status="finite-budget-qualified";a.Qualified=true;
end
function value=margin(a,b)
value=NaN;if all(isfinite([a b]))&&a>0&&b>0,value=2*(a-b)/(a+b);end
end
function v=features(caseID,F,C)
v=nan(1,7);if strlength(caseID)==0||isempty(F),return;end
assert(ismember('CaseID',F.Properties.VariableNames),'Prediction:FeatureSchema','Features require CaseID.');
hit=string(F.CaseID)==caseID;assert(nnz(hit)<=1,'Prediction:DuplicateFeature','Feature case IDs must be unique.');
if ~any(hit),return;end
metadata={'FamilyID','Split','Topology','Edge','Nseg','Db_mm','Eta'};
for k=1:numel(metadata)
 if ~ismember(metadata{k},F.Properties.VariableNames),error('Prediction:FeatureMetadata','Feature geometry metadata missing.');end
 if ~isequal(string(F{hit,metadata{k}}),string(C{1,metadata{k}})),return;end
end
cols={'SlendernessCatalogueLB_kg','SlendernessContinuousLB_kg','OtherLBShare','GravityBendingScale','CompressionEulerRatio','FeatureEnvelopeSeconds','FeatureDiagnosticSeconds'};
for j=1:numel(cols),if ismember(cols{j},F.Properties.VariableNames),v(j)=F{hit,cols{j}};end;end
end
function yes=truth(v)
if isnumeric(v)||islogical(v),yes=isfinite(v)&v==1;else,yes=ismember(lower(string(v)),["true","1"]);end
end


