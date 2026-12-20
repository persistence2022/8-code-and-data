function make_tower_decks(root,work)
oldpath=path;
guard=onCleanup(@()path(oldpath));
addpath(fullfile(root,'code','mechanics'),fullfile(root,'code','mass'),fullfile(root,'code','analysis','matlab'));
core_setup_paths(root);
addpath(fullfile(root,'vendor','Code_and_Data','code'));
oldthreads=maxNumCompThreads(2);
reset=onCleanup(@()maxNumCompThreads(oldthreads));
if ~isfolder(work),mkdir(work);end
ids={'D02_N06_T1','D03_N04_T1','V03_N04_T1','V03_N04_T4'};
angles=30;
n=8;
loadcase=3;
L=2500;
H=25000;
corners=[L L;H L;L H;H H];
names={'LL','HL','LH','HH'};
rows={};
for i=1:numel(ids)
 id=ids{i};
 base=study_mechanics_prepare(root,id,n,L,L);
 assert(base.Options.SwayRatio==0 && base.Options.BowRatio==0);
 for s=1:4
  k2=corners(s,1); k3=corners(s,2);
  E=prepare_apply_connection(base,struct('Mode','physical','K2_kNm',k2,'K3_kNm',k3));
  cfg=E.Cfg;
  M=E.Model;
  sys=beam_assemble(E,E.OriginalIDs);
  assert(cfg.Load.GravityAxialScale==1 && cfg.Load.GravityTransverseScale==1);
  assert(all(sys.ActiveReducedDofs));
  for j=1:numel(sys.ElementCache)
   sys.ElementCache{j}.Area=E.Sections.Area_mm2(sys.ElementCache{j}.SectionID);
  end
  ext=lt_external_load_vector(M,cfg.Load.Matrix(loadcase,:),deg2rad(angles));
  loading=struct('BaseNodes',M.BaseNodes,'InactiveGlobalDofs',[],...
   'GravityAcceleration_mm_per_s2',cfg.Load.Matrix(loadcase,5)*cfg.Material.Gravity*1000,'ExternalNodalLoads',ext);
  job=[id '_' names{s}];
  path0=fullfile(work,[job '.inp']);
  info=initial_write_abaqus_relative_model(path0,M,sys.ElementCache,cfg.Material,loading,'buckling');
  assert(info.FiniteRelativeSprings==height(E.ConnectionEndpoints)*2);
  text=replace(fileread(path0),sprintf('\r\n'),newline);
  r=strfind(text,'*BOUNDARY');
  q=strfind(text,'*DLOAD');
  p=strfind(text,'*OUTPUT');
  assert(isscalar(r)&&isscalar(q)&&isscalar(p)&&r<q&&q<p);
  bound=sprintf('%d, 1, 6\n',loading.BaseNodes);
  eig=sprintf('*STEP, NAME=BUCKLING, PERTURBATION\n*BUCKLE, EIGENSOLVER=SUBSPACE\n16, , 44, 130\n');
  output=sprintf('*OUTPUT, FIELD\n*NODE OUTPUT\nU, UR\n*END STEP\n');
  raw=[text(1:r-1),sprintf('*BOUNDARY\n'),bound,eig,text(q:p-1),output];
  f=fopen(path0,'wb');assert(f>0);
  len=fwrite(f,raw,'char');fclose(f);assert(len==numel(raw));
  hash=java.security.MessageDigest.getInstance('SHA-256');
  hash.update(uint8(raw));
  digest=lower(reshape(dec2hex(typecast(hash.digest(),'uint8'),2).',1,[]));
  rows(end+1,:)={job,id,angles,n,names{s},k2,k3,info.Beams,info.FiniteRelativeSprings,digest};
  fprintf('%s %d beams %d springs\n',job,info.Beams,info.FiniteRelativeSprings);
 end
end
vars={'Job','CaseID','AngleDeg','Segments','Setting','K2_kNm','K3_kNm','Beams','Springs','SHA256'};
writetable(cell2table(rows,'VariableNames',vars),fullfile(work,'input_manifest.csv'));
end
