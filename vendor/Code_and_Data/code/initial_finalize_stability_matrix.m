function receipt=initial_finalize_stability_matrix(out)
root=fileparts(fileparts(mfilename('fullpath')));
if nargin<1,out=fullfile(fileparts(root),'checks','mechanics','stability_matrix_guarded');end
oldpath=path;cleanup=onCleanup(@()path(oldpath));
addpath(fullfile(root,'code'),fullfile(root,'research_extension','code'),fullfile(root,'research','engine','analysis','code'));reference_paths();
context=initial_stability_cache_context(root,fullfile(out,'exploratory_protocol.json'));
T=readtable(fullfile(out,'stability_matrix.csv'));assert(height(T)==288);cases=unique(T.CaseID,'stable');rows={};refine={};
for j=1:numel(cases)
 id=cases{j};sub=T(strcmp(T.CaseID,id),:);
 for kappa=[0,1,10,inf]
  s=sub(sub.ReferenceKappa==kappa,:);[v,i]=min(s.CriticalUpper);
  rows(end+1,:)={id,kappa,min(s.CriticalLower),v,max(s.CriticalUpper),mean((s.CriticalLower+s.CriticalUpper)/2),...
   s.AngleDeg(i),s.DominantMember(i),s.DominantClass(i),sum(s.DominantClass==1),sum(s.DominantClass==2),sum(s.DominantClass==3),...
   min(s.LegEnergyFraction),max(s.LegEnergyFraction),min(s.BraceEnergyFraction),max(s.BraceEnergyFraction),min(s.CrossbarEnergyFraction),max(s.CrossbarEnergyFraction)};
 end
 [~,i]=min(sub.CriticalUpper);selected=sub(i,:);o=beam_default_options();o.Segments=8;o.Kappa=selected.ReferenceKappa;o.ComputeFatigue=false;
 identity=initial_stability_cache_identity(context,id,o,3,selected.AngleDeg);file=fullfile(out,[id '_minimum_n8.mat']);
 if isfile(file)||isfile([file '.receipt.json']),r=initial_stability_cache_io('load',file,identity);
 else,r=initial_initial_stress_stability(id,o,3,selected.AngleDeg);initial_stability_cache_io('save',file,identity,r);end
 writetable(r.ModeShapeSamples,fullfile(out,[id '_minimum_n8_mode.csv']));writetable(r.MemberModeSummary,fullfile(out,[id '_minimum_n8_members.csv']));
 a4=(selected.CriticalLower+selected.CriticalUpper)/2;a8=(r.StableLowerFactor+r.UnstableUpperFactor)/2;error=abs(a8-a4)/a8;
 refine(end+1,:)={id,selected.ReferenceKappa,selected.AngleDeg,a4,a8,error,...
  abs(r.PhysicalChordTotal_mm-selected.PhysicalChordTotal_mm),r.DominantModeMember,r.DominantModeMemberClass,error<.005};
 fprintf('%s minimum k%g A%d alpha4 %.9g alpha8 %.9g change %.4g%%\n',id,o.Kappa,selected.AngleDeg,a4,a8,100*error);
end
S=cell2table(rows,'VariableNames',{'CaseID','ReferenceKappa','MinimumLower','MinimumUpper','MaximumUpper','MeanFactor',...
 'MinimumAngleDeg','MinimumDominantMember','MinimumDominantClass','LegDominantDirections','BraceDominantDirections','CrossbarDominantDirections',...
 'MinLegEnergyFraction','MaxLegEnergyFraction','MinBraceEnergyFraction','MaxBraceEnergyFraction','MinCrossbarEnergyFraction','MaxCrossbarEnergyFraction'});
R=cell2table(refine,'VariableNames',{'CaseID','SelectedKappa','SelectedAngleDeg','CriticalFactorN4','CriticalFactorN8',...
 'RelativeMeshChange','PhysicalChordTotalChange_mm','N8DominantMember','N8DominantClass','MeshChangeBelowHalfPercent'});
finishedContext=initial_stability_cache_context(root,fullfile(out,'exploratory_protocol.json'));
assert(strcmp(context.SHA256,finishedContext.SHA256),'Lattice:CacheContextChangedDuringRun','Relevant inputs changed during refinement.');
writetable(S,fullfile(out,'direction_and_restraint_summary.csv'));writetable(R,fullfile(out,'minimum_state_n8_convergence.csv'));
makeFigures(S,R,out);receipt=struct('Pass',all(R.MeshChangeBelowHalfPercent),'MatrixRows',height(T),'RefinedCases',height(R),...
 'ContextSHA256',context.SHA256,'MaximumRelativeMeshChange',max(R.RelativeMeshChange),'MaximumPhysicalChordLengthChange_mm',max(R.PhysicalChordTotalChange_mm),...
 'Scope','LC3-only post-pilot exploration, fixed original sections; not material-nonlinear capacity or global topology optimum.');
f=fopen(fullfile(out,'finalization_receipt.json'),'w');fprintf(f,'%s',jsonencode(receipt,PrettyPrint=true));fclose(f);disp(receipt);
end
function makeFigures(S,R,out)
colors=[.03,.34,.63;.76,.20,.10];topology=[1,4];names={'X3','Lambda'};families={'C001','C002','C005'};panels=[1,2,5];
f=figure('Visible','off','Color','w','Position',[50,50,1400,470]);tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
for g=1:3
 nexttile;hold on;
 for j=1:2
  sub=S(strcmp(S.CaseID,sprintf('%s_T%d',families{g},topology(j))),:);x=(1:4)';
  fill([x;flipud(x)],[sub.MinimumLower;flipud(sub.MaximumUpper)],colors(j,:),'FaceAlpha',.12,'EdgeColor','none','HandleVisibility','off');
  plot(x,sub.MinimumUpper,'-o','Color',colors(j,:),'LineWidth',1.5,'MarkerSize',5,'DisplayName',names{j});
 end
 xticks(1:4);xticklabels({'0','1','10','M2 tied'});xlim([.85,4.15]);grid on;box on;xlabel('Reference restraint scale');
 ylabel('Elastic frozen-prestress critical factor');title(sprintf('%s (%d panels)',families{g},panels(g)));legend('Location','northwest');
end
sgtitle('LC3: lines show 12-direction minima; shaded bands show direction ranges');
savefig(f,fullfile(out,'Figure_Stability_Matrix.fig'));exportgraphics(f,fullfile(out,'Figure_Stability_Matrix.pdf'),'ContentType','vector');exportgraphics(f,fullfile(out,'Figure_Stability_Matrix.png'),'Resolution',220);close(f);
f=figure('Visible','off','Color','w','Position',[50,50,1150,1550]);tiledlayout(3,2,'TileSpacing','compact','Padding','compact');
for g=1:3
 for j=1:2
  id=sprintf('%s_T%d',families{g},topology(j));A=load(fullfile(out,[id '_minimum_n8.mat']));r=A.r;nexttile;hold on;
  shape=r.ModeShapeSamples;scale=4000;
  for member=unique(shape.PhysicalMember).'
   b=shape(shape.PhysicalMember==member,:);xyz=[b.X_mm,b.Y_mm,b.Z_mm]/1000;u=[b.ModeX,b.ModeY,b.ModeZ]*scale/1000;
   plot3(xyz(:,1),xyz(:,2),xyz(:,3),'-','Color',[.7,.7,.7],'LineWidth',.6,'HandleVisibility','off');
   c=colors(1,:);lw=.8;if member==r.DominantModeMember,c=[.8,.12,.08];lw=1.9;end
   plot3(xyz(:,1)+u(:,1),xyz(:,2)+u(:,2),xyz(:,3)+u(:,3),'-','Color',c,'LineWidth',lw,'HandleVisibility','off');
  end
  physicalNodes=unique(r.PhysicalConnectivity);p=r.NodeCoordinates_mm(physicalNodes,:)/1000;
  plot3(p(:,1),p(:,2),p(:,3),'.','Color',[.12,.12,.12],'MarkerSize',4,'HandleVisibility','off');
  ends=r.PhysicalConnectivity(r.DominantModeMember,:);
  for n=ends,pos=r.NodeCoordinates_mm(n,:)/1000;text(pos(1),pos(2),pos(3),sprintf(' N%d',n),'FontSize',8);end
  axis equal;grid on;view(37,18);xlabel('x (m)');ylabel('y (m)');zlabel('z (m)');
  row=R(strcmp(R.CaseID,id),:);title(sprintf('%s %s | angle %d deg | factor %.4f\nmember %d, class %d | kappa %g',...
   families{g},names{j},row.SelectedAngleDeg,row.CriticalFactorN8,r.DominantModeMember,r.DominantModeMemberClass,row.SelectedKappa),'FontSize',10);
 end
end
sgtitle({'Minimum sampled LC3 modes; physical nodes are black dots, dominant member is red',...
 'Mode amplitudes are arbitrary: maximum numerical-node translation is displayed as 4 m'});
savefig(f,fullfile(out,'Figure_Stability_Modes.fig'));exportgraphics(f,fullfile(out,'Figure_Stability_Modes.pdf'),'ContentType','vector');exportgraphics(f,fullfile(out,'Figure_Stability_Modes.png'),'Resolution',220);close(f);
end
