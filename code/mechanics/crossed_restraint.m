function summary=crossed_restraint(root,out,selection)
if nargin<3,selection=1:4;end
assert(all(ismember(selection,1:4)) && numel(unique(selection))==numel(selection));
if ~isfolder(out),mkdir(out);end
core_setup_paths(root); t=tic;
grid=[250;1000;2500;10000;100000]; [a,b]=ndgrid(grid);
stiff=[a(:),b(:)];[i,j]=ndgrid(1:5); pos=[i(:),j(:)];
theta=[30 60]; sol={};pairs={};qmax=[0,0];maxResidual=0;
for whichRun=selection(:)'
 n=4*(1+(whichRun>2));id="C005_T1";if mod(whichRun,2)==0,id="C005_T4";end
 fields=cell(25,2); E0=study_mechanics_prepare(root,char(id),n,250,250);
 for i=1:25
  E=prep(E0,i,stiff);
  for l=1:2
   [fields{i,l},d]=study_mechanics_reference(E,3,theta(l));maxResidual=max(maxResidual,d.MaximumRelativeResidual);
  end
 end
 v=nan(25,25,2,2);
 for i=1:25
  E=prep(E0,i,stiff);neighbours=[i;find(sum(abs(pos-pos(i,:)),2)==1)];
  ref=[fields{neighbours,1},fields{neighbours,2}];
  [z,err]=crossed_stability(E,ref,ismember(i,[1 25]));qmax=max(qmax,err);
  for l=1:2
   for k=1:numel(neighbours)
    j=neighbours(k);A=z((l-1)*numel(neighbours)+k,:);v(i,j,l,:)=A;
    sol(end+1,:)={char(id),theta(l),n,stiff(i,1),stiff(i,2),stiff(j,1),stiff(j,2),A(1),A(2)};
   end
  end
  if mod(i,5)==0,fprintf('%s n=%d, %d of 25 stiffness pairs, %.1f s\n',id,n,i,toc(t));end
 end
 for i=1:25
  for axis=1:2
   if pos(i,axis)==5,continue;end
   j=i+5^(axis-1);other=3-axis;
   assert(stiff(i,other)==stiff(j,other)&&stiff(i,axis)<stiff(j,axis));
   g=log(stiff(j,axis)/stiff(i,axis));
   for l=1:2
    ll=reshape(log(v(i,i,l,:)),1,2);lh=reshape(log(v(i,j,l,:)),1,2);
    hl=reshape(log(v(j,i,l,:)),1,2);hh=reshape(log(v(j,j,l,:)),1,2);
    d0=(hl-fliplr(ll))/g;d1=(hh-fliplr(lh))/g;
    f0=(lh-fliplr(ll))/g;f1=(hh-fliplr(hl))/g;
    net=(hh-fliplr(ll))/g;direct=(d0+d1)/2;shift=(f0+f1)/2;
    assert(abs(mean(net)-mean(direct)-mean(shift))<2e-13);
    pairs(end+1,:)=[{char(id),theta(l),n,axis+1,stiff(i,other),stiff(i,axis),stiff(j,axis)}, ...
     num2cell([net,d0,d1,f0,f1,direct,shift])];
   end
  end
 end
end
Z=cell2table(sol,'VariableNames',{'CaseID','Angle_deg','Segments','K2_kNm','K3_kNm','ForceK2_kNm','ForceK3_kNm','AlphaLower','AlphaUpper'});
T=cell2table(pairs,'VariableNames',{'CaseID','Angle_deg','Segments','VaryingAxis','Other_kNm','Low_kNm','High_kNm', ...
 'NetLower','NetUpper','DirectAtPL_L','DirectAtPL_U','DirectAtPH_L','DirectAtPH_U','FieldAtLow_L','FieldAtLow_U','FieldAtHigh_L','FieldAtHigh_U','DirectLower','DirectUpper','ShiftLower','ShiftUpper'});
assert(height(Z)==210*numel(selection)&&height(T)==80*numel(selection));
assert(all(T.DirectAtPL_U>=0&T.DirectAtPH_U>=0)&&maxResidual<1e-7);
write_numeric(Z,fullfile(out,'crossed_factors.csv'));write_numeric(T,fullfile(out,'crossed_secants.csv'));
summary=struct('Factors',height(Z),'Comparisons',height(T),'LargestAssemblyError',max(qmax),...
 'LargestStaticResidual',maxResidual,'NegativeByMesh',[sum(T.Segments==4&T.NetUpper<0),sum(T.Segments==8&T.NetUpper<0)],'ElapsedSeconds',toc(t));
disp(summary);
end
function E=prep(E0,i,s)
E=prepare_apply_connection(E0,struct('Mode','physical','K2_kNm',s(i,1),'K3_kNm',s(i,2)));
assert(isequal(E.Model.Elements,E0.Model.Elements)&&isequal(E.OriginalIDs,E0.OriginalIDs));
end
function write_numeric(T,p)
f=fopen(p,'w','n','UTF-8');assert(f>=0);g=onCleanup(@()fclose(f));fprintf(f,'%s\n',strjoin(T.Properties.VariableNames,','));
for i=1:height(T)
 fprintf(f,'%s',T.CaseID{i});fprintf(f,',%.17g',T{i,2:end});fprintf(f,'\n');
end
end
