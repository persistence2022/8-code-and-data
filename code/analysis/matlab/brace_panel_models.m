function summary=brace_panel_models(root,out,counts)
if nargin<3,counts=2:20;end
if ~isfolder(out),mkdir(out);end
assert(numel(unique(counts))==numel(counts)&&all(ismember(counts,2:20)));
core_setup_paths(root);
input=fullfile(root,'inputs','mass');
blocks=readtable(fullfile(input,'outer_blocks.csv'),'TextType','string');
cat=readtable(fullfile(input,'catalogue.csv'),'TextType','string');
diam=cat.D_mm;thick=cat.T_mm;
area=pi*thick.*(diam-thick);
gyr=sqrt(diam.^2+(diam-2*thick).^2)/4;
assert(height(cat)==763&&height(blocks)==8);
assert(max(abs(area-cat.Area_mm2))<1e-7&&max(abs(gyr-cat.RadiusGyration_mm))<1e-8);
rho=7.85e-6;u=0.8*(1+1e-4+1e-12);chi=1-2/50;
cc=4*pi*(1-chi^2)/(1+chi^2);
paired=cell(0,11);members=cell(0,8);start=tic;
for i=1:height(blocks)
 for n=counts(:)'
  key=char(blocks.BlockID(i));v=zeros(2,3);longest=zeros(2,n);steel=zeros(2,n);
  for m=1:2
   types=[1 4];t=types(m);
   id=sprintf('%s_N%02d_T%d',key,n,t);
   def=struct('CaseID',id,'Edge',4,'Topology',t,'Nseg',n,'Db_mm',blocks.Db_mm(i),'Eta',blocks.Eta(i));
   cfg=study_case_config(def,1);
   M=lt_build_model(cfg);
   assert(abs(M.LatticeTopElevation_mm-81900)<1e-6);
   el=M.Elements(M.Elements.MemberClass==2,:);
   assert(height(el)==(24-8*m)*n);
   x=M.Nodes(el.NodeI,:)-M.Nodes(el.NodeJ,:);
   spans=sqrt(sum(x.^2,2));
   for j=1:n
    panel=el.Panel==j;len=spans(panel);
    assert(numel(len)==24-8*m&&numel(unique(el.GroupID(panel)))==1);
    total=sum(len);long=max(len);longest(m,j)=long;steel(m,j)=total;
    required=long/(180*u);
    list=find(gyr>=required);assert(~isempty(list));
    [a,k]=min(area(list));sec=cat.ID(list(k));
    cont=rho*total*cc*required^2;
    discrete=rho*total*a;
    assert(discrete>=cont-1e-9);
    members(end+1,:)={id,j,numel(len),long,total,sec,cont,discrete};
    v(m,:)=v(m,:)+[total,cont,discrete];
   end
  end
  ratio=v(1,:)./v(2,:);span=longest(1,:)./longest(2,:);
  assert(max(abs(steel(1,:)./steel(2,:)-ratio(1)))<1e-10);
  assert(max(span)-min(span)<1e-10&&ratio(1)>1&&max(span)<1);
  paired(end+1,:)={key,n,ratio(1),mean(span),v(1,2),v(2,2),ratio(2),v(1,3),v(2,3),ratio(3),sign(ratio(2)-1)~=sign(ratio(3)-1)};
 end
end
A=cell2table(members,'VariableNames',{'CaseID','Panel','Members','MaxSpan_mm','TotalLength_mm','CatalogueID','ContinuousMass_kg','DiscreteMass_kg'});
B=cell2table(paired,'VariableNames',{'Block','Count','LengthRatio','MaxSpanRatio','ContinuousX_kg','ContinuousLambda_kg','ContinuousRatio','DiscreteX_kg','DiscreteLambda_kg','DiscreteRatio','OrderingChanged'});
assert(height(A)==16*sum(counts)&&height(B)==8*numel(counts));
writetable(A,fullfile(out,'model_braces.csv'));writetable(B,fullfile(out,'model_ratios.csv'));
summary=struct('Geometries',2*height(B),'Groups',height(A),'Members',sum(A.Members),...
 'Crossings',sum(B.OrderingChanged),'ElapsedSeconds',toc(start));
end
