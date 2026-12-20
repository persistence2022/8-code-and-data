function o=pred_options(overrides)

o=struct('TopologyPair',[],'ExpectedBudgetCalls',[],'RequiredStarts', ...
 ["commonRoleSmall","commonRoleMid","commonRoleLarge"],'MinimumFeasibleStarts',1, ...
 'MaximumStartRelativeSpread',Inf,'SignTolerance',[],'AllowPilotTraining',true, ...
 'Folds',5,'MinimumTrainingFamilies',6,'Lambdas',[.1 1 10 100], ...
 'Bases',["linear","quadratic"],'TrainingContextID',"",'Purpose',"training");
if nargin>0
 names=fieldnames(overrides);
 for i=1:numel(names)
  assert(isfield(o,names{i}),'Prediction:UnknownOption','Unknown option: %s',names{i});
  o.(names{i})=overrides.(names{i});
 end
end
validateattributes(o.TopologyPair,{'numeric'},{'vector','numel',2,'integer','>=',1,'<=',6});
assert(numel(unique(o.TopologyPair))==2,'Prediction:Pair','An ordered pair of distinct topologies is required.');
o.TopologyPair=o.TopologyPair(:).';
validateattributes(o.ExpectedBudgetCalls,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(o.MinimumFeasibleStarts,{'numeric'},{'scalar','integer','>=',1,'<=',numel(o.RequiredStarts)});
validateattributes(o.MaximumStartRelativeSpread,{'numeric'},{'scalar','nonnegative','real'});
assert(~isnan(o.MaximumStartRelativeSpread),'Prediction:SpreadRule','MaximumStartRelativeSpread must be nonnegative or Inf.');
validateattributes(o.SignTolerance,{'numeric'},{'scalar','nonnegative','finite','<',2});
validateattributes(o.Folds,{'numeric'},{'scalar','integer','>=',2});
validateattributes(o.MinimumTrainingFamilies,{'numeric'},{'scalar','integer','>=',4});
validateattributes(o.Lambdas,{'numeric'},{'vector','numel',4,'positive','finite'});
assert(all(o.Lambdas>=.1)&&numel(unique(o.Lambdas))==4,'Prediction:Regularization','Four distinct lambda values >=0.1 are required.');
assert(isequal(string(o.Bases(:).'),["linear","quadratic"]),'Prediction:Basis','The fixed two-basis comparison is required.');
o.RequiredStarts=string(o.RequiredStarts(:).');
assert(numel(unique(o.RequiredStarts))==numel(o.RequiredStarts)&&all(strlength(o.RequiredStarts)>0),'Prediction:Starts','Start labels must be unique and nonempty.');
assert(isscalar(o.AllowPilotTraining)&&islogical(o.AllowPilotTraining),'Prediction:PilotFlag','AllowPilotTraining must be logical scalar.');
o.TrainingContextID=string(o.TrainingContextID);o.Purpose=string(o.Purpose);
assert(isscalar(o.TrainingContextID)&&strlength(o.TrainingContextID)>0,'Prediction:Context','Supply a nonempty locked context identifier.');
assert(isscalar(o.Purpose)&&ismember(o.Purpose,["training","prediction","evaluation"]),'Prediction:Purpose','Invalid purpose.');
end

