function receipt=check_sector_algorithm(dest)




root=fileparts(fileparts(fileparts(mfilename('fullpath'))));addpath(fullfile(root,'code','mechanics'));core_setup_paths(root);addpath(fullfile(root,'code','mass'));
if nargin<1||isempty(dest),dest=fullfile(root,'results','independent_diagnostics',char(java.util.UUID.randomUUID));end
if ~isfolder(dest),mkdir(dest);end

in=load(fullfile(root,'checks','mass','D01_N06_T1_harmonic_box.mat'));H=in.H;
sectors=[0 5;5 90;90 180;180 270;270 360;359 360];err=0;checks=0;scaledError=0;allWithin=true;
for l=1:size(H.A_N,3)
 for k=1:size(sectors,1)
  left=sectors(k,1);right=sectors(k,2);prod=core_sector_prestress_upper(H,l,left,right);out=zeros(size(prod));
  for e=1:numel(prod)
   v=-Inf;
   for ep=1:2
    a=H.A_N(e,ep,l);b=H.B_N(e,ep,l);c=H.C_N(e,ep,l);theta=atan2(c,b)*180/pi;points=[left right];
    for turn=-1:2,t=theta+360*turn;if t>=left && t<=right,points(end+1)=t;end,end
    v=max(v,max(a+b*cos(points*pi/180)+c*sin(points*pi/180)));
   end
   out(e)=max(0,v+H.NumericalPadding_N);
  end
  err=max(err,max(abs(prod-out)));scaledError=max(scaledError,max(abs(prod-out)./max(1,abs(out))));allWithin=allWithin&&all(abs(prod-out)<=1e-8+1e-12*abs(out));checks=checks+numel(prod);
 end
end
opt=beam_default_options();opt.Segments=in.Q.Segments;opt.ComputeFatigue=false;opt.SwayRatio=0;opt.BowRatio=0;E=prepare_prepare_design(in.cfg,in.ids,opt,H.Connection);Hfresh=core_prestress_harmonics(E);assert(max(abs(Hfresh.A_N-H.A_N),[],'all')<1e-6);H=Hfresh;sys=beam_assemble(E,E.OriginalIDs);c=sys.ElementCache{1};p=jsondecode(fileread(fullfile(root,'protocol','continuous_direction_stability_initial.json')));
fake=H;fake.A_N(:)=0;fake.B_N(:)=0;fake.C_N(:)=0;fake.A_N(1,:,:)=2*4*pi^2*c.SectionEI/c.Length^2;fake.NumericalPadding_N=0;
Q=core_continuous_stability(E,fake,p);T=Q.TrialTable;leaf=T(T.Level==numel(p.AngleSectorWidths_deg),:);coverage=true;
for l=1:size(H.A_N,3)
 A=leaf(leaf.LoadCase_0All==l,:);[~,ix]=sort(A.Left_deg);A=A(ix,:);coverage=coverage&&height(A)==72&&all(abs(A.Right_deg-A.Left_deg-5)<1e-12)&&abs(A.Left_deg(1))<1e-12&&abs(A.Right_deg(end)-360)<1e-12&&all(abs(A.Left_deg(2:end)-A.Right_deg(1:end-1))<1e-12);
end
pass=allWithin && ~Q.Pass && ~Q.RootBoxPass && coverage && all(~T.Pass) && all(strcmp(T.Failure,'Beam:UnstableInternalBeamMode'));
receipt=struct('Pass',pass,'SectorComponentChecks',checks,'MaximumSectorDiscrepancy_N',err,'MaximumScaledDiscrepancy',scaledError,'Criterion','1e-8 N + 1e-12 relative, as specified in continuous_validation_scope.json.','SyntheticFailTrials',height(T),'SyntheticFailLeaves',height(leaf),'CoverageAllRows',coverage,'Scope','Sector arithmetic and recursive-failure verification using synthetic harmonics that violate the internal-mode guard.');
writetable(T,fullfile(dest,'synthetic_failed_sector_trials.csv'));core_write_json(fullfile(dest,'sector_algorithm_receipt.json'),receipt);disp(receipt);assert(pass);
end
