function E=prepare_apply_connection(E,c)

if ~isfield(c,'Mode'),c.Mode='original_kappa';end
if strcmp(c.Mode,'original_kappa')
 if ~isfield(c,'Kappa'),c.Kappa=E.Options.Kappa;end
 assert(c.Kappa==E.Options.Kappa,'study:KappaMismatch','Set opt.Kappa and connection.Kappa consistently.');
 E.Connection=c;return
end
assert(strcmp(c.Mode,'physical'),'study:UnknownConnection');
assert(isfield(c,'K2_kNm')&&isscalar(c.K2_kNm)&&c.K2_kNm>=0&&~isnan(c.K2_kNm));
if ~isfield(c,'K3_kNm'),c.K3_kNm=inf;end
assert(isscalar(c.K3_kNm)&&c.K3_kNm>0&&~isnan(c.K3_kNm),'study:InvalidM3Spring');
ns=E.Options.Segments;rows={};
for m=1:height(E.Physical.Elements)
 for d=[5 11]
  if ~E.Physical.Release(m,d),continue;end
  if d==5,e=(m-1)*ns+1;else,e=m*ns;end
  assert(~E.Physical.Release(m,d+1),'study:UnexpectedOriginalM3Release','This scenario assumes originally rigid M3 at selected M2 endpoints.');
  E.Springs(e,d)=c.K2_kNm*1e6;E.Springs(e,d+1)=c.K3_kNm*1e6;
  rows(end+1,:)={m,e,d,c.K2_kNm,c.K3_kNm};
 end
end
E.Connection=c;E.ConnectionEndpoints=cell2table(rows,'VariableNames',{'PhysicalMember','NumericalElement','LocalM2DOF','K2_kNm','K3_kNm'});
E.ConnectionInterpretation='Uncalibrated physical stiffness scenario. M2 at originally released physical endpoints; finite M3 replaces original rigid M3 at the same endpoints. Other releases unchanged.';
end
