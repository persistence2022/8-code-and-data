function compare_anchors(destination,root)
if nargin<2
    root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
end
if nargin<1
    destination=fileparts(mfilename('fullpath'));
end
if ~isfolder(destination),mkdir(destination);end
old=path;
restorePath=onCleanup(@()path(old));
addpath(fullfile(root,'code','mechanics'));
core_setup_paths(root);
threads=maxNumCompThreads(2);
restoreThreads=onCleanup(@()maxNumCompThreads(threads));
data=readtable(fullfile(root,'extended','modal_study','path.csv'),'TextType','string');
ids=unique(data.CaseID);
assert(numel(ids)==4 && all(data.Force=="LL"))
results=table;
for i=1:numel(ids)
    id=ids(i);
    source=sortrows(data(data.CaseID==id,:),'t');
    assert(isequal(source.t,(0:20)'/20))
    [K0,K1,G]=matrices(root,char(id));
    D=spdiags(1./sqrt(diag((K0+K1)/2)),0,size(G,1),size(G,1));
    K0=symmetric(D*K0*D);
    K1=symmetric(D*K1*D);
    G=symmetric(D*G*D);
    V=zeros(size(G,1),5);
    for j=1:5
        s=(j-1)/4;
        K=(1-s)*K0+s*K1;
        v=first_mode(K,G,D);
        assert(abs((v'*K*v)/source.Factor(5*j-4)-1)<1e-7)
        V(:,j)=v;
    end
    indices={[1 2 5],[1 3 5],[1 4 5],1:5};
    names=["Quarter","Midpoint","ThreeQuarter","Five"];
    for j=1:numel(indices)
        basis=V(:,indices{j});
        A=symmetric(basis'*K0*basis);
        B=symmetric(basis'*K1*basis);
        C=symmetric(basis'*G*basis);
        assert(rcond(A+B)>1e-10)
        factor=zeros(21,1);
        for k=1:21
            t=source.t(k);
            R=chol((1-t)*A+t*B);
            value=max(eig(symmetric(R'\C/R)));
            assert(value>0)
            factor(k)=1/value;
        end
        assert(all(factor>=source.Factor*(1-1e-7)))
        assert(all(factor<=source.TwoModeFactor*(1+1e-7)))
        if j==2
            assert(all(abs(factor./source.ThreeModeFactor-1)<1e-7))
        end
        rows=table(repmat(id,21,1),repmat(names(j),21,1),source.t,factor,...
            'VariableNames',{'CaseID','Basis','t','RitzFactor'});
        results=[results;rows];
    end
end
writetable(results,fullfile(destination,'anchor_factors.csv'))
end

function A=symmetric(A)
A=(A+A')/2;
end

function v=first_mode(K,G,D)
[L,flag,order]=chol(K,'lower','vector');
assert(flag==0)
n=size(K,1);
gg=G(order,order);
opt=struct('tol',1e-13,'maxit',2000,'disp',0,'p',56,'issym',true,'isreal',true,'v0',sin((1:n)'));
[V,M,flag]=eigs(@(x)L\(gg*(L'\x)),n,2,'largestreal',opt);
[mu,idx]=max(diag(M));
assert(flag==0 && mu>0)
v=zeros(n,1);
v(order)=L'\V(:,idx);
v(order)=L'\(L\(gg*v(order)));
v=v/sqrt(v'*G*v);
lam=v'*K*v;
u=D\(K*v);
w=D\(G*v);
assert(norm(u-lam*w)/(norm(u)+lam*norm(w))<1e-7 && abs(mu*lam-1)<1e-7)
end

function [K0,K1,G]=matrices(root,id)
L=2500;
H=25000;
E=study_mechanics_prepare(root,id,8,L,L);
[P,audit]=study_mechanics_reference(E,3,30);
assert(audit.MaximumRelativeResidual<1e-7)
corners=[L H;H L];
for j=1:2
    T=prepare_apply_connection(E,struct('Mode','physical','K2_kNm',corners(j,1),'K3_kNm',corners(j,2)));
    system=beam_assemble(T,T.OriginalIDs);
    c=layout(T,system);
    if j==1
        C=c;
        G=work(C,P);
        K0=initial_augmented_stability_matrix(C,0);
    else
        assert(isequal(c.Active,C.Active) && isequal(c.InternalDofs,C.InternalDofs) && isequal(c.Constraint,C.Constraint))
        K1=initial_augmented_stability_matrix(c,0);
    end
end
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
