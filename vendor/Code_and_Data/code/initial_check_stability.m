function T=initial_check_stability(outputDirectory)

rows={};EI=2.06e15;L=10000;P0=pi^2*EI/L^2;
for segments=[2,4]
 for kind=["pin","fixed","cantilever"]
  if kind=="pin",expected=1;elseif kind=="fixed",expected=4;else,expected=.25;end
  r=initial_bracket_stability(@(a)column(a,segments,kind));
  error=abs((r.StableLowerFactor+r.UnstableUpperFactor)/2-expected)/expected;
  pass=r.StableLowerFactor<=expected+1e-12&&r.UnstableUpperFactor>=expected-1e-12&&error<3e-7;
  rows(end+1,:)={char(kind),segments,expected,r.StableLowerFactor,r.UnstableUpperFactor,error,r.ScaledEigenResidual,pass};
 end
end
T=cell2table(rows,'VariableNames',{'Boundary','Segments','ExpectedFactor','Lower','Upper','RelativeError','EigenResidual','Pass'});
if nargin>0,writetable(T,fullfile(outputDirectory,'rev_stability_euler_checks.csv'));end
assert(all(T.Pass),'Lattice:EulerCheckFailure');disp(T);
 function K=column(alpha,n,boundary)
  K=zeros(2*(n+1));
  for e=1:n
   b=beam_beamcolumn_plane(EI,L/n,alpha*P0,0);id=2*(e-1)+(1:4);K(id,id)=K(id,id)+b.K;
  end
  if boundary=="pin",fixed=[1,2*n+1];elseif boundary=="fixed",fixed=[1,2,2*n+1,2*n+2];else,fixed=[1,2];end
  active=setdiff(1:size(K,1),fixed);K=sparse(K(active,active));
 end
end
