function equilibrium_bounds(destination)
here = fileparts(mfilename('fullpath'));
narginchk(1,1)
if ~isfolder(destination), mkdir(destination); end
root = fileparts(fileparts(here));
old = path;
restorePath = onCleanup(@()path(old));
addpath(fullfile(root,'code','mechanics'));
core_setup_paths(root);
prior = maxNumCompThreads(2);
restoreThreads = onCleanup(@()maxNumCompThreads(prior));
archive = readtable(fullfile(root,'results','mechanics','common_restraint',...
    'common_factors.csv'),'TextType','string');
ids = unique(archive.CaseID);
ids = ids(startsWith(ids,["D","V"]));
ids = [ids(endsWith(ids,"T4")); ids(endsWith(ids,"T1"))];
assert(numel(ids)==48 && nnz(endsWith(ids,"T4"))==24)
for n = [8 4]
    rows = table;
    for j = 1:numel(ids)
        id = ids(j);
        model = study_mechanics_prepare(root,char(id),n,2500,25000);
        for theta = [30 60]
            ref = archive(archive.CaseID==id & archive.Segments==n & archive.Angle_deg==theta,:);
            peak = id=="V03_N04_T4" && theta==30 && n==8;
            [r,extra] = pair(model,theta,ref,peak);
            rows = [rows; r];
            if peak, writetable(extra,fullfile(destination,'minimax.csv')); end
        end
    end
    writetable(rows,fullfile(destination,sprintf('paired_n%d.csv',n)));
end
end

function [r,extra] = pair(model,theta,ref,peak)
settings = [2500 25000;25000 2500];
K = cell(1,2); G = cell(1,2);
for j = 1:2
    T = prepare_apply_connection(model,struct('Mode','physical',...
        'K2_kNm',settings(j,1),'K3_kNm',settings(j,2)));
    [P,audit] = study_mechanics_reference(T,3,theta);
    assert(audit.MaximumRelativeResidual<1e-7)
    C = layout(T,beam_assemble(T,T.OriginalIDs));
    if j==1
        firstLayout = C;
    else
        assert(isequal(C.Active,firstLayout.Active) && ...
            isequal(C.InternalDofs,firstLayout.InternalDofs) && ...
            isequal(C.Constraint,firstLayout.Constraint))
    end
    K{j} = initial_augmented_stability_matrix(C,0);
    G{j} = work(C,P);
end
m = size(K{1},1);
D = spdiags(1./sqrt(diag((K{1}+K{2})/2)),0,m,m);
for j=1:2
    K{j} = symmetric(D*K{j}*D);
    G{j} = symmetric(D*G{j}*D);
end
[lh,x] = first(K{1},G{1},D);
[hl,y] = first(K{2},G{2},D);
wx = x'*G{2}*x; wy = y'*G{1}*y;
assert(wx>0 && wy>0)
B = {lh*G{1},hl*G{2}};
rho = first((K{1}+K{2})/2,(B{1}+B{2})/2,D);
assert(rho>1)
sf = zeros(1,2);
for j = 1:2
    q = ref.K2_kNm==settings(j,1) & ref.K3_kNm==settings(j,2) & ...
        ref.ForceK2_kNm==settings(j,1) & ref.ForceK3_kNm==settings(j,2);
    assert(nnz(q)==1)
    sf(j) = (ref.AlphaLower(q)+ref.AlphaUpper(q))/2;
end
r = table(ref.CaseID(1),ref.Segments(1),3,theta,lh,hl,wx,wy,...
    rho*(lh+hl)/2,100*(rho-1),sf(1),sf(2),...
    100*(lh/sf(1)-1),100*(hl/sf(2)-1),...
    'VariableNames',{'CaseID','Segments','LoadCase','AngleDeg',...
    'LH','HL','WorkHLonLH','WorkLHonHL','AuxiliaryFactor','LowerPct',...
    'StabilityLH','StabilityHL','DifferenceLHPct','DifferenceHLPct'});
extra = table;
if peak
    extra = optimum(K,B,D,x,y,r);
end
end

function p = optimum(K,B,D,x,y,r)
lo = 0; hi = 1; left = x; right = y;
best = 0;
for step = 1:24
    t = (lo+hi)/2;
    [rho,v] = first((1-t)*K{1}+t*K{2},(1-t)*B{1}+t*B{2},D);
    if rho>best, best=rho; end
    if v'*(K{2}*v-rho*(B{2}*v))>0
        lo = t; left = v;
    else
        hi = t; right = v;
    end
end
if left'*B{1}*right<0, right=-right; end
W = [left right];
for j=1:2
    A{j} = W'*K{j}*W;
    C{j} = W'*B{j}*W;
end
a=0; b=1;
ratio=zeros(1,2);
for step=1:52
    z=(a+b)/2; u=[1-z;z];
    for j=1:2
        g = u'*C{j}*u;
        assert(g>0)
        ratio(j)=(u'*A{j}*u)/g;
    end
    if ratio(2)>ratio(1), a=z; else, b=z; end
end
assert(abs(ratio(1)-ratio(2))<1e-7 && abs(max(ratio)-best)<1e-7)
p = [r(:,1:4), table(lo,hi,round(100*(best-1),9),round(100*(max(ratio)-1),9),...
    'VariableNames',{'HLWeightLow','HLWeightHigh','LowerPct','TrialUpperPct'})];
end

function A = symmetric(A)
A=(A+A')/2;
end

function [lam,v] = first(K,G,D)
[L,flag,order] = chol(K,'lower','vector');
assert(flag==0)
n = size(K,1);
gg = G(order,order);
opt = struct('tol',1e-13,'maxit',2000,'disp',0,'p',56,...
    'issym',true,'isreal',true,'v0',sin((1:n)'));
[V,M,flag] = eigs(@(x)L\(gg*(L'\x)),n,2,'largestreal',opt);
[mu,idx] = max(diag(M));
assert(flag==0 && mu>0)
v = zeros(n,1);
v(order) = L'\V(:,idx);
v(order) = L'\(L\(gg*v(order)));
v = v/sqrt(v'*G*v);
lam = v'*K*v;
u = D\(K*v);
w = D\(G*v);
assert(norm(u-lam*w)/(norm(u)+lam*norm(w))<1e-7 && abs(mu*lam-1)<1e-7)
[~,flag,~] = chol(K-(1-1e-7)*lam*G,'lower','vector');
assert(flag==0)
end

function C=layout(E,A)
ne=numel(A.ElementCache);nd=6*size(E.Model.Nodes,1);
next=nd;inner=cell(ne,1);
for e=1:ne
 nr=nnz(isfinite(A.ElementCache{e}.Springs));inner{e}=next+(1:nr);next=next+nr;
end
ni=next-nd;nr=size(E.Model.Constraint.C,2);
C=struct('Elements',{A.ElementCache},'Prestress',zeros(ne,1),'InternalDofs',{inner},...
 'TotalDofs',next,'Constraint',blkdiag(E.Model.Constraint.C,speye(ni)),...
 'Active',[find(A.ActiveReducedDofs(:));nr+(1:ni)']);
end
function G=work(C,P)
ne=numel(C.Elements);M=C.Constraint(:,C.Active);
ii=cell(ne,1);jj=ii;vv=ii;
R=diag([1 -1 1 -1]);iy=[2 6 8 12];iz=[3 5 9 11];
for e=1:ne
 t=C.Elements{e};l=t.Length;
 h=find(isfinite(t.Springs));Z=[t.T zeros(12,numel(h))];Z(h,:)=0;Z(h,13:end)=eye(numel(h));
 X=Z(iy,:);Y=R*Z(iz,:);
 Q=[36 3*l -36 3*l;3*l 4*l^2 -3*l -l^2;-36 -3*l 36 -3*l;3*l -l^2 -3*l 4*l^2]/(30*l);
 val=X'*Q*X+Y'*Q*Y;
 ids=[t.Dofs(:);C.InternalDofs{e}(:)];[a,b]=ndgrid(ids,ids);
 mask=find(val~=0);ii{e}=a(mask);jj{e}=b(mask);
 vv{e}=reshape(val(mask),[],1)*P(e);
end
d=C.TotalDofs;G=M'*sparse(vertcat(ii{:}),vertcat(jj{:}),vertcat(vv{:}),d,d)*M;
G=(G+G')/2;
end
