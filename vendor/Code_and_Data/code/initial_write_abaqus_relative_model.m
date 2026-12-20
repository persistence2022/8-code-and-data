function manifest=initial_write_abaqus_relative_model(file,M,cache,mat,loading,stepKind)



nodes=M.Nodes;connect=[M.Elements.NodeI,M.Elements.NodeJ];equations={};aux=[];
for e=1:numel(cache)
 c=cache{e};
 for side=1:2
  k=c.Springs(6*(side-1)+(4:6));if all(isinf(k)),continue;end
  joint=connect(e,side);nodes(end+1,:)=nodes(joint,:);beam=size(nodes,1);connect(e,side)=beam;
  for d=1:3,equations{end+1}=[beam,d,1;joint,d,-1];end
  finite=find(isfinite(k)&k>0);an=zeros(size(finite));
  for j=1:numel(finite),nodes(end+1,:)=nodes(joint,:);an(j)=size(nodes,1);aux(end+1,:)=[an(j),k(finite(j))];end
  tied=find(isinf(k));A=zeros(numel(tied)+numel(finite),6+numel(finite));
  for j=1:numel(tied),v=c.R(tied(j),:);A(j,1:6)=[v,-v];end
  for j=1:numel(finite),v=c.R(finite(j),:);A(numel(tied)+j,1:6)=[-v,v];A(numel(tied)+j,6+j)=1;end


  pivots=[];
  for j=1:numel(tied)
   available=setdiff(1:3,pivots);[~,z]=max(abs(A(j,available)));p=available(z);assert(abs(A(j,p))>1e-10);
   A(j,:)=A(j,:)/A(j,p);
   for t=1:size(A,1),if t~=j,A(t,:)=A(t,:)-A(t,p)*A(j,:);end,end
   pivots(end+1)=p;
  end
  pivots=[pivots,6+(1:numel(finite))];
  labels=[repmat(beam,3,1),(4:6)';repmat(joint,3,1),(4:6)';an(:),6*ones(numel(an),1)];
  for j=1:size(A,1)
   nz=find(abs(A(j,:))>1e-13);nz=[pivots(j),setdiff(nz,pivots(j),'stable')];
   equations{end+1}=[labels(nz,:),A(j,nz).'];
  end
 end
end
f=fopen(file,'w');assert(f>0);cleanup=onCleanup(@()fclose(f));
fprintf(f,'*HEADING\nIndependent relative-rotation beam and spring model\n*PREPRINT, ECHO=NO, MODEL=NO, HISTORY=NO\n*NODE, NSET=ALLNODES\n');
for n=1:size(nodes,1),fprintf(f,'%d, %.16g, %.16g, %.16g\n',n,nodes(n,:));end
fprintf(f,'*ELEMENT, TYPE=B33, ELSET=ALLBEAMS\n');
for e=1:numel(cache),fprintf(f,'%d, %d, %d\n',e,connect(e,:));end
fprintf(f,'*NORMAL, TYPE=ELEMENT\n');
for e=1:numel(cache),for n=connect(e,:),fprintf(f,'%d, %d, %.16g, %.16g, %.16g\n',e,n,cache{e}.R(3,:));end,end
for e=1:numel(cache)
 c=cache{e};fprintf(f,'*ELSET, ELSET=E%d\n%d\n',e,e);
 fprintf(f,'*BEAM GENERAL SECTION, SECTION=GENERAL, ELSET=E%d, DENSITY=%.16g\n',e,mat.Density/1000);
 fprintf(f,'%.16g, %.16g, 0., %.16g, %.16g\n',c.Area,c.SectionEI/mat.E,c.SectionEI/mat.E,c.TorsionStiffness*c.Length/mat.G);
 fprintf(f,'%.16g, %.16g, %.16g\n',c.R(2,:));fprintf(f,'%.16g, %.16g\n',mat.E,mat.G);
end
for j=1:size(aux,1)
 fprintf(f,'*ELEMENT, TYPE=SPRING1, ELSET=SPR%d\n%d, %d\n*SPRING, ELSET=SPR%d\n6\n%.16g\n',j,numel(cache)+j,aux(j,1),j,aux(j,2));
end
for j=1:numel(equations)
 eq=equations{j};fprintf(f,'*EQUATION\n%d\n',size(eq,1));
 for t=1:size(eq,1)
  fprintf(f,'%d, %d, %.16g',eq(t,:));
  if mod(t,4)==0||t==size(eq,1),fprintf(f,'\n');else,fprintf(f,', ');end
 end
end
if ~isempty(M.TopSlaveNodes)
 fprintf(f,'*NSET, NSET=TOPRIGID\n');ids(f,M.TopSlaveNodes);
 fprintf(f,'*RIGID BODY, REF NODE=%d, TIE NSET=TOPRIGID\n',M.MasterNode);
end
fprintf(f,'*BOUNDARY\n');for n=loading.BaseNodes(:).',fprintf(f,'%d, 1, 6\n',n);end
for n=aux(:,1).',fprintf(f,'%d, 1, 5\n',n);end
for d=loading.InactiveGlobalDofs(:).',fprintf(f,'%d, %d, %d\n',floor((d-1)/6)+1,mod(d-1,6)+1,mod(d-1,6)+1);end
if strcmp(stepKind,'buckling'),fprintf(f,'*STEP, NAME=BUCKLING, PERTURBATION\n*BUCKLE, EIGENSOLVER=LANCZOS\n5,\n');
else,fprintf(f,'*STEP, NAME=LINEAR, PERTURBATION\n*STATIC\n');end
fprintf(f,'*DLOAD\nALLBEAMS, GRAV, %.16g, 0., 0., -1.\n',loading.GravityAcceleration_mm_per_s2);
if any(loading.ExternalNodalLoads~=0)
 fprintf(f,'*CLOAD\n');for d=find(loading.ExternalNodalLoads~=0).',fprintf(f,'%d, %d, %.16g\n',floor((d-1)/6)+1,mod(d-1,6)+1,loading.ExternalNodalLoads(d));end
end
fprintf(f,'*OUTPUT, FIELD\n*NODE OUTPUT\nU, UR, RF, RM\n*ELEMENT OUTPUT, ELSET=ALLBEAMS\nSF, SM\n*NODE PRINT, NSET=ALLNODES\nU, UR\n*END STEP\n');
manifest=struct('File',file,'OriginalNodes',size(M.Nodes,1),'AllNodes',size(nodes,1),'Beams',numel(cache),...
 'FiniteRelativeSprings',size(aux,1),'ConstraintEquations',numel(equations),'Step',stepKind,...
 'Interpretation','Auxiliary scalar coordinate equals the local relative rotation. SPRING1 acts on this coordinate, not a physical joint rotation.');
end
function ids(f,v)
for j=1:numel(v),fprintf(f,'%d',v(j));if j<numel(v),fprintf(f,', ');end,end;fprintf(f,'\n');
end
