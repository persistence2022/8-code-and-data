function r=core_bracket_stability(operator,relativeTolerance,maximumFactor)


if nargin<2,relativeTolerance=1e-7;end
if nargin<3,maximumFactor=256;end
K0=operator(0);scale=1./sqrt(abs(diag(K0)));
assert(all(isfinite(scale)),'Lattice:ZeroActiveDiagonal','Active zero-load diagonal must be nonzero.');
D=spdiags(scale,0,numel(scale),numel(scale));
[stable,~]=trial(0);assert(stable,'Lattice:UnstableZeroLoad','The zero-load active operator must be positive definite.');
lo=0;hi=1;calls=1;reason='';
while true
 [ok,reason]=trial(hi);calls=calls+1;
 if ~ok,break;end
 lo=hi;hi=2*hi;
 assert(hi<=maximumFactor,'Lattice:NoCriticalFactor','No energy loss below declared maximum factor.');
end
while hi-lo>relativeTolerance*max(1,hi)
 mid=(lo+hi)/2;[ok,why]=trial(mid);calls=calls+1;
 if ok,lo=mid;else,hi=mid;reason=why;end
end
modeFactor=max(0,lo-max(1e-6,1e-6*lo));Km=operator(modeFactor);Ks=D*Km*D;
[V,e]=eig(full((Ks+Ks.')/2),'vector');[emin,j]=min(e);v=V(:,j);mode=D*v;
residual=norm(Ks*v-emin*v)/max(1,norm(Ks,'fro'));
r=struct('StableLowerFactor',lo,'UnstableUpperFactor',hi,'BracketWidth',hi-lo,...
 'ModeEvaluationFactor',modeFactor,'SmallestScaledModeEigenvalue',emin,...
 'ScaledEigenResidual',residual,'FailureAtUpper',reason,'OperatorCalls',calls,...
 'ReducedMode',mode,'RelativeTolerance',relativeTolerance,...
 'Scope','Elastic frozen-first-order-prestress positive-energy threshold. Not nonlinear collapse capacity.');
[sortedEigenvalues,order]=sort(e);nm=min(6,numel(e));r.LowestScaledEigenvalues=sortedEigenvalues(1:nm);r.ReducedModeBasis=D*V(:,order(1:nm));
 function [ok,why]=trial(alpha)
  why='nonpositive-assembled-energy';
  try
   K=operator(alpha);A=D*K*D;[~,flag]=chol((A+A.')/2);ok=flag==0;
  catch err
   if ismember(string(err.identifier),["Beam:UnstableInternalBeamMode","Beam:BeamColumnPole"])
    ok=false;why=err.identifier;
   else,rethrow(err);end
  end
 end
end
