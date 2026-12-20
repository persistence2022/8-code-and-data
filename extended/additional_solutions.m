function additional_solutions(root,out,mode,indices)
if ~isfolder(out),mkdir(out);end
old=path;guard=onCleanup(@()path(old));
addpath(fullfile(root,'code','mass'),fullfile(root,'code','mechanics'),fullfile(root,'code','analysis','matlab'),fullfile(root,'checks','numerical_checks'),fullfile(root,'checks','mechanism_checks'));
core_setup_paths(root);
oldthreads=maxNumCompThreads(2);restore=onCleanup(@()maxNumCompThreads(oldthreads));
L=2500; H=25000; M=(H+L)/2; tic
if strcmp(mode,'midpoint')
 t=readtable(fullfile(root,'results','mass_analysis','qualified_designs.csv'),'TextType','string');
 assert(height(t)==48)
 if nargin<4,indices=1:96;end
 for k=indices
  id=char(t.CaseID(ceil(k/2)));n=8-4*mod(k+1,2);
  name=fullfile(out,sprintf('m_%s_%d.csv',id,n));
  base=study_mechanics_prepare(root,id,n,L,L);
  P=[]; rows={};
  for q=[L H]
   E=setting(base,q,q);
   for theta=[30 60]
    [v,a]=study_mechanics_reference(E,3,theta);assert(a.MaximumRelativeResidual<1e-7);
    P=[P v(:)];rows(end+1,:)={id,n,q,theta,a.MaximumRelativeResidual};
   end
  end
  [aa,err]=crossed_stability(setting(base,M,M),P,true);assert(max(err)<5e-12);
  T=cell2table([rows num2cell(aa)],'VariableNames',{'CaseID','Segments','ForceK','Angle_deg','StaticResidual','Lower','Upper'});
  writetable(T,name)
  fprintf('%s n=%d elapsed %.2f s\n',id,n,toc);
 end
elseif strcmp(mode,'polygon')
 ids={'D04_N03_T1','D04_N03_T4','V03_N04_T1','V03_N04_T4','D01_N06_T1','D01_N06_T4'};
 if nargin<4,indices=[1 2 3 4 7 8 9 10];end
 corners=[L L;H L;L H;H H];
 for task=indices
  id=ids{mod(task-1,6)+1};n=4+4*(task>6);base=study_mechanics_prepare(root,id,n,L,L);
  for j=1:4
   E=setting(base,corners(j,1),corners(j,2));E.CaseID=id;
   harmonics=core_prestress_harmonics(E);assert(harmonics.StaticResidual<1e-7);
   [~,ix]=unique(E.Cfg.Load.Matrix,'rows','stable');assert(numel(ix)==14);
   avg=@(v) reshape(mean(v,2),size(v,1),[]);
   A=avg(harmonics.A_N);B=avg(harmonics.B_N);C=avg(harmonics.C_N);
   angles=0:15:345;
   [th,r]=ndgrid(angles,ix);r=r(:)';th=th(:)';
   [v,a]=study_mechanics_reference(E,3,30);
   delta=max(abs(v-A(:,3)-B(:,3)*cosd(30)-C(:,3)*sind(30)))/max(abs(v));assert(delta<1e-9);

   inner=A(:,r)+B(:,r).*cosd(th)+C(:,r).*sind(th);
   outer=A(:,r)+(B(:,r).*cosd(th+7.5)+C(:,r).*sind(th+7.5))/cosd(7.5);
   [a1,i1]=minimum_stability(E,inner);
   [a2,i2]=minimum_stability(E,outer);
   assert(a2(1)<=a1(2));
   T=table(string(id),n,corners(j,1),corners(j,2),a2(1),a2(2),a1(1),a1(2),r(i1),th(i1),r(i2),th(i2)+7.5,delta,harmonics.StaticResidual,'VariableNames',{'CaseID','Segments','K2','K3','OuterLower','OuterUpper','InnerLower','InnerUpper','InnerRow','InnerAngle','OuterRow','OuterAngle','ForceError','StaticResidual'});
   writetable(T,fullfile(out,sprintf('p_%s_%d_%d.csv',id,n,j)))
   fprintf('%s n=%d corner=%d %.7g to %.7g elapsed %.1f s\n',id,n,j,a2(1),a1(2),toc)
  end
 end
else
 error('Use midpoint or polygon')
end
end
function E=setting(base,k2,k3)
E=prepare_apply_connection(base,struct('Mode','physical','K2_kNm',k2,'K3_kNm',k3));
assert(isequal(base.Model.Elements,E.Model.Elements)&&isequal(base.OriginalIDs,E.OriginalIDs));
end

