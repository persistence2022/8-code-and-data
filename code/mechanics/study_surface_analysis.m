function receipt=study_surface_analysis(stageRoot,source,out)

if nargin<3,out=source;end
if ~isfolder(out),mkdir(out);end
inputRecords=computation_inputs(stageRoot,{fullfile(source,'states.csv'),[mfilename('fullpath') '.m']},false);
T=readtable(fullfile(source,'states.csv'),'TextType','string');T=T(T.Group=="primary",:);assert(height(T)==200);
grid=[250 1000 2500 10000 100000];bounds={};secants={};mixed={};
for id=["C005_T1","C005_T4"]
 for angle=[30 60]
  for k2=grid
   for k3=grid
    own=get(id,angle,k2,k3,"own");fixed=get(id,angle,k2,k3,"P0");h3=get(id,angle,k2,grid(end),"P0");h2=get(id,angle,grid(end),k3,"P0");
    lo=min(h3.ExactLowerFactor,h2.ExactLowerFactor);hi=min(h3.ExactUpperFactor,h2.ExactUpperFactor);v=fixed.ExactLowerFactor;assert(v<=hi+1e-10);
    limit="high-M2";if h3.ExactLowerFactor<=h2.ExactLowerFactor,limit="high-M3";end
    bounds(end+1,:)={id,angle,k2,k3,own.ExactLowerFactor,v,h3.ExactLowerFactor,h2.ExactLowerFactor,lo,hi,(lo-v)/v,(own.ExactLowerFactor-v)/v,own.ExactGlobalM2Fraction,fixed.ExactGlobalM2Fraction,fixed.ExactDominantClass,fixed.RelativeSpectralGap12,limit,k2~=grid(end)&&k3~=grid(end)};
   end
  end
  for field=["own","P0"]
   for axis=[2 3]
    for other=grid
     for j=1:4
      low=grid(j);high=grid(j+1);
      if axis==2,a=get(id,angle,low,other,field);b=get(id,angle,high,other,field);else,a=get(id,angle,other,low,field);b=get(id,angle,other,high,field);end
      va=a.ExactLowerFactor;vb=b.ExactLowerFactor;
      secants(end+1,:)={id,angle,field,axis,other,low,high,va,vb,log(vb/va)/log(high/low),(vb-va)/va};
     end
    end
   end
   for j=1:4
    for k=1:4
     a=get(id,angle,grid(j),grid(k),field);b=get(id,angle,grid(j+1),grid(k),field);c=get(id,angle,grid(j),grid(k+1),field);d=get(id,angle,grid(j+1),grid(k+1),field);
     delta=log(d.ExactLowerFactor*a.ExactLowerFactor/(b.ExactLowerFactor*c.ExactLowerFactor));
     mixed(end+1,:)={id,angle,field,grid(j),grid(j+1),grid(k),grid(k+1),delta,delta/(log(grid(j+1)/grid(j))*log(grid(k+1)/grid(k))),expm1(delta)};
    end
   end
  end
 end
end
B=cell2table(bounds,'VariableNames',{'CaseID','AngleDeg','K2_kNm','K3_kNm','OwnFactor','P0Factor','HighM3SliceFactor','HighM2SliceFactor','TwoSliceUpperLowerEndpoint','TwoSliceUpperUpperEndpoint','RelativeUpperGap','OwnRelativeToP0','OwnM2Fraction','P0M2Fraction','P0Class','P0RelativeSpectralGap12','LimitingSlice','InteriorOfHighBoundary'});
S=cell2table(secants,'VariableNames',{'CaseID','AngleDeg','ForceField','VaryingAxis','OtherAxisStiffness_kNm','LowStiffness_kNm','HighStiffness_kNm','LowFactor','HighFactor','SignedLogSecantSensitivity','SignedOrdinaryRelativeChange'});
M=cell2table(mixed,'VariableNames',{'CaseID','AngleDeg','ForceField','K2Low','K2High','K3Low','K3High','MixedLogDifference','MixedLogSecant','MultiplicativeInteraction'});
writetable(B,fullfile(out,'two_slice_upper_bound.csv'));writetable(S,fullfile(out,'signed_log_sensitivities.csv'));writetable(M,fullfile(out,'mixed_log_secants.csv'));
computation_verify_inputs(stageRoot,inputRecords);
receipt=struct('Pass',true,'FiniteElementCalls',0,'BoundPoints',height(B),'InteriorPoints',nnz(B.InteriorOfHighBoundary),'SignedSecants',height(S),'MixedLogRectangles',height(M),'SourceDirectory',source,'OutputDirectory',out,'InputFiles',inputRecords);
core_write_json(fullfile(out,'slice_bound_analysis_receipt.json'),receipt);
 function q=get(id,angle,k2,k3,field)
  q=T(T.CaseID==id&T.AngleDeg==angle&T.K2_kNm==k2&T.K3_kNm==k3&T.ForceField==field,:);assert(height(q)==1);
 end
end
