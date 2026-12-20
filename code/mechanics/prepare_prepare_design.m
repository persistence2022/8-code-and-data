function E=prepare_prepare_design(cfg,sectionIDs,opt,connection)

if nargin<3||isempty(opt),opt=beam_default_options();end
if nargin<4||isempty(connection),connection=struct('Mode','original_kappa','Kappa',opt.Kappa);end
caseID='provided-design';physical=lt_build_model(cfg);sections=lt_section_library(cfg);
assert(numel(sectionIDs)==height(physical.Groups),'study:SectionAssignmentSize');
assert(all(sectionIDs>=1 & sectionIDs<=height(sections) & sectionIDs==round(sectionIDs)),'study:SectionAssignmentValues');
originalIDs=sectionIDs(:);n=height(physical.Elements);ns=opt.Segments;
nodes=physical.Nodes;H=cfg.Geometry.Hwt;
nodes(:,1)=nodes(:,1)+opt.SwayRatio*nodes(:,3);
nodePairs=zeros(n*ns,2);parent=repelem((1:n)',ns);releases=false(n*ns,12);springs=inf(n*ns,12);
bowData=zeros(n*ns,3);analytic=strcmp(opt.BowModel,'analytic-sine');
for e=1:n
 ni=physical.Elements.NodeI(e);nj=physical.Elements.NodeJ(e);L=physical.Elements.Length_mm(e);
 axisR=lt_rotation_matrix(physical.Nodes(ni,:),physical.Nodes(nj,:));

 p=nodes(ni,:);v=nodes(nj,:)-p;chain=zeros(ns+1,1);chain([1,end])=[ni;nj];
 for j=1:ns-1
  s=j/ns;nodes(end+1,:)=p+s*v+(~analytic)*opt.BowRatio*L*sin(pi*s)*axisR(3,:);chain(j+1)=size(nodes,1);
 end
 id=(e-1)*ns+(1:ns);nodePairs(id,:)=[chain(1:end-1),chain(2:end)];
 if analytic,bowData(id,:)=[repmat(opt.BowRatio*L,ns,1),repmat(pi/ns,ns,1),(0:ns-1)'*pi/ns];end
 releases(id(1),1:6)=physical.Release(e,1:6);releases(id(end),7:12)=physical.Release(e,7:12);
 sec=sections(originalIDs(physical.Elements.GroupID(e)),:);
 kval=opt.Kappa*cfg.Material.E*sec.I_mm4/L;
 for j=id
  springs(j,releases(j,:))=0;
  for dof=[5,11],if releases(j,dof),springs(j,dof)=kval;end,end
 end
end
model=physical;model.Nodes=nodes;model.Release=releases;
model.Elements=physical.Elements(parent,:);model.Elements.ElementID=(1:n*ns)';
model.Elements.ParentID=parent;model.Elements.NodeI=nodePairs(:,1);model.Elements.NodeJ=nodePairs(:,2);
model.Elements.Length_mm=vecnorm(nodes(nodePairs(:,2),:)-nodes(nodePairs(:,1),:),2,2);
arc=accumarray(parent,model.Elements.Length_mm,[n,1],@sum);



physical.Elements.NominalLength_mm=physical.Elements.Length_mm;
physical.Elements.Length_mm=arc;
if opt.IndependentMembers
 physical.Elements.GroupID=(1:n)';physical.Groups=physical.Groups(physical.Elements.GroupID*0+1,:);
 physical.Groups.GroupID=(1:n)';physical.Groups.MemberClass=physical.Elements.MemberClass;
 physical.Groups.GroupName="M"+string((1:n)');model.Groups=physical.Groups;

 base=lt_build_model(cfg);originalIDs=sectionIDs(base.Elements.GroupID);
 model.Elements.GroupID=parent;
end
ng=height(physical.Groups);
physical.Groups.TotalMemberLength_mm=accumarray(physical.Elements.GroupID,arc,[ng,1],@sum);
physical.Groups.MaximumMemberLength_mm=accumarray(physical.Elements.GroupID,arc,[ng,1],@max);
model.Groups=physical.Groups;model.Constraint=lt_constraint_matrix(model);
E=struct('CaseID',char(caseID),'Cfg',cfg,'Model',model,'Physical',physical,'Sections',sections,...
 'OriginalIDs',originalIDs(:),'Springs',springs,'Options',opt,'SourceCase',struct(),...
 'LatticeHeight_mm',H,'Parent',parent,'BowData',bowData,...
 'LengthConvention','Analytic bow uses reference straight member measure (small-slope theory); polygon comparison uses actual polyline arc. FE subsegments never define slenderness support length.');
E=prepare_apply_connection(E,connection);
end
