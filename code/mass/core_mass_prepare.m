function receipt=core_mass_prepare(stageRoot)
stageRoot=core_mass_init(stageRoot);pfile=fullfile(stageRoot,'protocol','mass_design_planned.json');p=jsondecode(fileread(pfile));
out=fullfile(stageRoot,'inputs','mass');if ~isfolder(out),mkdir(out);end
protocolSHA=study_sha256(pfile,true);expected=core_geometry_context(stageRoot);
if isfile(fullfile(out,'geometry_receipt.json'))
 old=jsondecode(fileread(fullfile(out,'geometry_receipt.json')));assert(strcmp(old.ProtocolSHA256,protocolSHA));core_cache_manifest('verify',out,expected);receipt=old;return;
end
old=readtable(fullfile(stageRoot,'vendor','Code_and_Data','research','engine','analysis','vendor','reference_engine','data','confirmatory_cases.csv'),'TextType','string');
rows={};members={};groups={};nodes={};angleGrid={};blocks={};
for split=["development","evaluation"]
 if split=="development",db=p.DevelopmentDb_mm;eta=p.DevelopmentEta;prefix='D';else,db=p.EvaluationDb_mm;eta=p.EvaluationEta;prefix='V';end
 b=0;
 for d=db(:)'
  for e=eta(:)'
   b=b+1;block=sprintf('%s%02d',prefix,b);
   assert(~any(old.Edge==p.Edge & old.Db_mm==d & abs(old.Eta-e)<1e-12),'study:OldOuterBlock','The proposed outer block duplicates an inherited family.');
   ng=p.CandidatePanelCounts(:)';angs=zeros(size(ng));
   for j=1:numel(ng)
    r=caseRow(block,split,1,ng(j),d,e,NaN);cfg=study_case_config(r,p.SearchAngleStep_deg);m=lt_build_model(cfg);angs(j)=faceAngle(m,cfg);
    angleGrid(end+1,:)={block,char(split),d,e,ng(j),angs(j)};
   end
   choices=nchoosek(1:numel(ng),3);scores=zeros(size(choices,1),1);target=p.ReferenceX3FaceAngles_deg(:)';
   for j=1:size(choices,1),scores(j)=sum((angs(fliplr(choices(j,:)))-target).^2);end
   [score,win]=min(scores);nChoice=ng(fliplr(choices(win,:)));
   blocks(end+1,:)={block,char(split),d,e,nChoice(1),nChoice(2),nChoice(3),score};
   for j=1:3
    for topo=p.Topologies(:)'
     r=caseRow(block,split,topo,nChoice(j),d,e,target(j));cfg=study_case_config(r,p.SearchAngleStep_deg);m=lt_build_model(cfg);sec=lt_section_library(cfg);
     B=analysis_certified_bound(m,sec,cfg,cfg.Optimization.GrowTolerance);fa=faceAngle(m,cfg);
     ni=m.Nodes(m.Elements.NodeI,:);nj=m.Nodes(m.Elements.NodeJ,:);dv=nj-ni;theta=atan2d(abs(dv(:,3)),hypot(dv(:,1),dv(:,2)));
     rows(end+1,:)={char(r.CaseID),char(r.FamilyID),block,char(split),topo,p.Edge,nChoice(j),d,e,target(j),fa,height(m.Elements),height(m.Groups),B.MassLowerBound_kg,B.RelaxedCataloguePossible};
     T=m.Elements;T.CaseID=repmat(string(r.CaseID),height(T),1);T.Xi=ni(:,1);T.Yi=ni(:,2);T.Zi=ni(:,3);T.Xj=nj(:,1);T.Yj=nj(:,2);T.Zj=nj(:,3);T.Angle3D_deg=theta;members{end+1}=T;
     G=m.Groups;G.CaseID=repmat(string(r.CaseID),height(G),1);G.LowerArea_mm2=B.GroupMinimumArea_mm2;G.LowerSectionRow=B.SectionRows;G.LowerGroupMass_kg=B.GroupMassLowerBound_kg;groups{end+1}=G;
     N=array2table([(1:size(m.Nodes,1))',m.Nodes],'VariableNames',{'NodeID','X_mm','Y_mm','Z_mm'});N.CaseID=repmat(string(r.CaseID),height(N),1);nodes{end+1}=N;
     caseData=struct('Row',r,'Cfg',cfg,'Model',m,'Sections',sec,'Bound',B);save(fullfile(out,[char(r.CaseID) '.mat']),'caseData','-v7');
    end
   end
  end
 end
end
T=cell2table(rows,'VariableNames',{'CaseID','FamilyID','BlockID','Partition','Topology','Edge','Nseg','Db_mm','Eta','X3TargetAngle_deg','ActualFaceAngle_deg','PhysicalMembers','Groups','LowerBound_kg','CataloguePossible'});
writetable(T,fullfile(out,'geometry_registry.csv'));writetable(vertcat(members{:}),fullfile(out,'physical_members.csv'));writetable(vertcat(groups{:}),fullfile(out,'groups_and_bounds.csv'));writetable(vertcat(nodes{:}),fullfile(out,'nodes.csv'));writetable(sec,fullfile(out,'catalogue.csv'));
writetable(cell2table(angleGrid,'VariableNames',{'BlockID','Partition','Db_mm','Eta','Nseg','X3FaceAngle_deg'}),fullfile(out,'panel_assignment_candidates.csv'));
writetable(cell2table(blocks,'VariableNames',{'BlockID','Partition','Db_mm','Eta','N_for40','N_for45','N_for50','SquaredAngleDeviation'}),fullfile(out,'outer_blocks.csv'));
receipt=struct('ProtocolSHA256',protocolSHA,'MATLAB',version,'GeometryCases',height(T),'OuterBlocks',8,'ExistingOuterBlockOverlap',false,'Source','Geometry constructed from code; no mechanical evaluation of the new blocks yet.','CreatedUTC',char(datetime('now','TimeZone','UTC')));
core_writejson(fullfile(out,'geometry_receipt.json'),receipt);core_cache_manifest('seal',out,expected);disp(T);

 function r=caseRow(block,split,topo,n,d,e,target)
  r=table(string(sprintf('%s_N%02d_T%d',block,n,topo)),string(sprintf('%s_N%02d',block,n)),string(block),string(split),topo,p.Edge,n,d,e,target,'VariableNames',{'CaseID','FamilyID','BlockID','Partition','Topology','Edge','Nseg','Db_mm','Eta','X3TargetAngle_deg'});
 end
end
function a=faceAngle(m,cfg)
 j=find(m.Elements.MemberClass==2,1);i=m.Nodes(m.Elements.NodeI(j),:);k=m.Nodes(m.Elements.NodeJ(j),:);dv=k-i;
 residual=zeros(cfg.Geometry.Edge,1);along=residual;
 for f=1:cfg.Geometry.Edge
  phi=(2*f-1)*pi/cfg.Geometry.Edge;n=[cos(phi),sin(phi)];t=[-sin(phi),cos(phi)];
  zi=[i(3);k(3)];rad=cfg.Geometry.Db/2+(cfg.Geometry.Dt-cfg.Geometry.Db)/2*zi/m.LatticeTopElevation_mm;
  residual(f)=max(abs([i(1:2);k(1:2)]*n'-rad*cos(pi/cfg.Geometry.Edge)));along(f)=abs(dv(1:2)*t');
 end
 [err,id]=min(residual);assert(err<1e-7);a=atan2d(abs(dv(3)),along(id));
end
