function receipt=test_fatigue_partition(stageRoot)
addpath(fullfile(stageRoot,'code','mass'));core_mass_init(stageRoot);rng(73519,'twister');
out=fullfile(stageRoot,'checks','numerical_checks');diary(fullfile(out,'kernel_execution.log'));guard=onCleanup(@()diary('off'));
cfg=lt_default_config();p=lt_fatigue_options(cfg.Fatigue);rows={};checks=0;worst=0;
r=logspace(6,12,128)';M=struct('CycleRange_Nmm',[r;r(1:8);0],'Mean_Nmm',zeros(137,1),'Cycles',[1+1000*rand(136,1);500]);
n=1500;t=(2*(rand(n,1)>.5)-1).*10.^(-15+12*rand(n,1));th=12+48*rand(n,1);fc=45+26*(rand(n,1)>.5);
compare('random signed, repeated ranges',t,th,fc,M,true);
[~,sn]=lt_fatigue_sn_life(zeros(128,1),25*ones(128,1),45*ones(128,1),p);
k=sn.KneeCycleRange_MPa./(r*(p.GammaM*p.GammaN*p.GammaF));edge=[k-eps(k);k;k+eps(k)];
compare('S-N knee adjacent doubles',edge,25*ones(size(edge)),45*ones(size(edge)),M,true);
edge=[0;realmin;1e-200;1e-100;1e100;realmax/2];compare('zero underflow overflow',edge,25*ones(size(edge)),45*ones(size(edge)),M,true);
empty=M;empty.Cycles(:)=0;compare('empty positive counts',t,th,fc,empty,true);
extreme=M;extreme.CycleRange_Nmm(1)=realmin;compare('exceptional range fallback',t,th,fc,extreme,true);
T=cell2table(rows,'VariableNames',{'Case','Values','OriginalFastUsable','NewFastUsable','MaximumScaledDifference','MaximumDirectScaledDifference','NewAlgorithm','CorrectionIterations','Pass'});writetable(T,fullfile(out,'fatigue_kernel_checks.csv'));disp(T);
receipt=struct('Pass',all(T.Pass),'Cases',height(T),'DamageValuesChecked',checks,'MaximumScaledDifference',worst,'MATLAB',version,'ProtocolSHA256',core_file_hash(fullfile(out,'fatigue_partition_addendum.json')),'FreshComputation',true,'FinishedUTC',char(datetime('now','TimeZone','UTC')));
core_writejson(fullfile(out,'fatigue_kernel_receipt.json'),receipt);assert(receipt.Pass);disp(receipt);
 function compare(name,t,th,fc,M,direct)
  [a,~,ua]=lt_fatigue_damage_range_only(t,th,fc,M,p);[b,ab,ub]=study_fatigue_damage_range_only(t,th,fc,M,p);assert(ua==ub);
  [aa,~]=lt_fatigue_damage_transfers(t,0,th,fc,M,p);[bb,~]=study_fatigue_damage_transfers(t,0,th,fc,M,p);
  err=scaled(aa,bb);if ua,err=max([err;scaled(a,b)]);end
  de=0;if direct
   dd=zeros(size(t));for j=find(M.Cycles(:)>0)'
    life=lt_fatigue_sn_life(abs(t)*M.CycleRange_Nmm(j),th,fc,p);dd=dd+M.Cycles(j)./life;
   end
   de=scaled(dd,bb);
  end
  corr=0;if isfield(ab,'PartitionCorrectionIterations'),corr=ab.PartitionCorrectionIterations;end
  ok=err<=1e-12 && de<=1e-12;rows(end+1,:)={name,numel(t),ua,ub,err,de,ab.Algorithm,corr,ok};checks=checks+numel(t);worst=max([worst,err,de]);
 end
end
function e=scaled(a,b)
assert(isequal(isinf(a),isinf(b))&&isequal(isnan(a),isnan(b)),'study:DamageNonfiniteMismatch','Nonfinite classifications differ.');
ix=isfinite(a)&isfinite(b);e=max(abs(a(ix)-b(ix))./max(1,max(abs(a(ix)),abs(b(ix)))),[],'all');if isempty(e),e=0;end
end
