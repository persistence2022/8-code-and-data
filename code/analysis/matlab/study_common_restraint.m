function summary=study_common_restraint(root,out,tasks)
if ~isfolder(out),mkdir(out);end
core_setup_paths(root);
base=computation_archive(root,'mass');
mass=dir(fullfile(base,'*','completed.json'));
assert(numel(mass)==48);
names=cell(50,1);names(1:2)={'C005_T1';'C005_T4'};key=cell(48,1);
for j=1:48
 f=fullfile(mass(j).folder,'completed.json');a=jsondecode(fileread(f));assert(a.CommonQualified);
 names{j+2}=a.CaseID;key{j}=core_file_hash(f);
 assert(strcmp(fullfile(base,a.CaseID),mass(j).folder));
end
assert(numel(unique(names))==50);
if nargin<3,tasks=1:100;end
assert(numel(unique(tasks))==numel(tasks)&&all(ismember(tasks,1:100)));
context=identity(root,names,key);
tmp=fullfile(out,'states',context);
if ~isfolder(tmp),mkdir(tmp);end
values={};mxResidual=0;mxError=0;newCount=0;timer=tic;
for j=tasks(:)'
 id=names{ceil(j/2)};n=4*(1+(mod(j,2)==0));
 file=fullfile(tmp,sprintf('%s_n%d.mat',id,n));
 if isfile(file)&&isfile([file '.sha256'])&&strcmp(strtrim(fileread([file '.sha256'])),core_file_hash(file))
  data=load(file,'part');part=data.part;
 else
  part=solve_one(root,id,n);
  part.context=context;
  save(file,'part','-v7');
  fp=fopen([file '.sha256'],'wt');assert(fp>=0);fprintf(fp,'%s\n',core_file_hash(file));fclose(fp);
  newCount=newCount+1;
 end
 assert(strcmp(part.context,context)&&isequal(part.id,id)&&part.n==n&&size(part.data,1)==28);
 assert(all(cell2mat(part.data(:,8))>0) && all(cell2mat(part.data(:,8))<cell2mat(part.data(:,9))));
 values=[values;part.data];
 mxResidual=max(mxResidual,part.resid);mxError=max(mxError,part.err);
 fprintf('Case %d, %s, n=%d. Computed %d cases in %.1f s.\n',j,id,n,newCount,toc(timer));
end
assert(strcmp(context,identity(root,names,key)));
Z=cell2table(values,'VariableNames',{'CaseID','Angle_deg','Segments','K2_kNm','K3_kNm','ForceK2_kNm','ForceK3_kNm','AlphaLower','AlphaUpper'});
assert(height(Z)==28*numel(tasks)&&mxResidual<1e-7&&mxError<5e-12);
if numel(tasks)==100
 writenum(Z,fullfile(out,'common_factors.csv'));
else
 writenum(Z,fullfile(out,'subset_factors.csv'));
end
summary=struct('Factors',height(Z),'MeshDesigns',numel(tasks),'NewCalculations',newCount,...
 'LargestAssemblyError',mxError,'LargestStaticResidual',mxResidual,'Context',context,'ElapsedSeconds',toc(timer));
end

function sig=identity(root,names,key)
base=computation_archive(root,'mass');
files=cellfun(@(s)fullfile(base,s,'completed.json'),names(3:end),'UniformOutput',false);
current=cellfun(@core_file_hash,files,'UniformOutput',false);
assert(isequal(current,key));
bundle=struct('Designs',{names},'Inputs',{current},'Source',core_file_hash([mfilename('fullpath') '.m']), ...
 'StructuralModel',core_mass_context(root),'ArchiveMap',core_file_hash(fullfile(root,'inputs','archive_selection.json')), ...
 'Platform',computer,'Runtime',version);
sig=study_sha256(jsonencode(bundle),false);
end

function part=solve_one(root,id,n)
a=2500;b=25000;
k=[a a;b a;a b;b b];angles=[30 60];fields=cell(4,2);resid=0;
needed={1:4,[2 1 4],[3 1 4],[4 2 3 1]};
ref=study_mechanics_prepare(root,id,n,a,a);
for i=1:4
 E=setting(ref,k(i,:));
 for j=1:2
  [fields{i,j},d]=study_mechanics_reference(E,3,angles(j));
  resid=max(resid,d.MaximumRelativeResidual);
 end
end
err=0;rows=cell(28,9);nrow=0;
for i=1:4
 E=setting(ref,k(i,:));ix=needed{i};v=[fields{ix,1},fields{ix,2}];
 [u,e]=crossed_stability(E,v,i==1||i==4);err=max(err,max(e));
 for j=1:2
  for m=1:numel(ix)
   target=(j-1)*numel(ix)+m;nrow=nrow+1;
   rows(nrow,:)={id,angles(j),n,k(i,1),k(i,2),k(ix(m),1),k(ix(m),2),u(target,1),u(target,2)};
  end
 end
end
assert(nrow==28);
part=struct('id',id,'n',n,'data',{rows},'err',err,'resid',resid);
end

function E=setting(ref,k)
E=prepare_apply_connection(ref,struct('Mode','physical','K2_kNm',k(1),'K3_kNm',k(2)));
assert(isequal(E.Model.Elements,ref.Model.Elements)&&isequal(E.OriginalIDs,ref.OriginalIDs));
end

function writenum(Z,path)
fid=fopen(path,'w','n','UTF-8');assert(fid>=0);endfile=onCleanup(@()fclose(fid));
fprintf(fid,'%s\n',strjoin(Z.Properties.VariableNames,','));
for i=1:height(Z)
 fprintf(fid,'%s',Z.CaseID{i});fprintf(fid,',%.17g',Z{i,2:end});fprintf(fid,'\n');
end
end
