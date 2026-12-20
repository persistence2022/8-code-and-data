function modal = lt_solve_flexible_modes(K, M, requestedModes)




if size(K,1) ~= size(K,2) || ~isequal(size(K),size(M)) ...
        || any(~isfinite(nonzeros(K))) || any(~isfinite(nonzeros(M))) ...
        || ~isscalar(requestedModes) || requestedModes < 1 || mod(requestedModes,1)
    error('LatticeTowerMechanics:InvalidModalInput','Invalid modal matrix or mode count.');
end
K = sparse(0.5*(K+K.')); M = sparse(0.5*(M+M.'));
active = full(max(abs(K),[],2)) > 0;
if any(full(max(abs(M(~active,:)),[],2)) > 0)
    error('LatticeTowerMechanics:MassiveZeroStiffnessDOF', ...
        'A zero-stiffness coordinate carries inertia; no positive-mode filtering is allowed.');
end
Ka = 1000*K(active,active); Ma = M(active,active);
if isempty(Ka) || any(diag(Ka) <= 0)
    error('LatticeTowerMechanics:NonpositiveModalStiffness','Flexible stiffness must be positive definite.');
end
D = spdiags(1./sqrt(diag(Ka)),0,size(Ka,1),size(Ka,1));
Ks = D*Ka*D; Ms = D*Ma*D;
[~,p] = chol(Ks);
if p ~= 0
    error('LatticeTowerMechanics:NonpositiveModalStiffness', ...
        'Rigid/mechanism/unstable stiffness was found; positive modes cannot certify it.');
end
massNorm = norm(Ms,1);
if massNorm == 0
    error('LatticeTowerMechanics:NoModalMass','The model contains no active inertia.');
end
[~,p] = chol(Ms+1e-12*massNorm*speye(size(Ms)));
if p ~= 0
    error('LatticeTowerMechanics:IndefiniteModalMass','Modal inertia must be positive semidefinite.');
end
n = size(Ks,1); k = min(requestedModes,n);
if n <= 64 || k >= n-1
    [V,mu] = eig(full(Ms),full(Ks),'vector');
else
    [V,L,flag] = eigs(Ms,Ks,k,'largestreal', ...
        'Tolerance',1e-11,'MaxIterations',3000);
    if flag ~= 0
        error('LatticeTowerMechanics:ModalIterationFailure','Requested eigenpairs did not converge.');
    end
    mu = diag(L);
end
if any(abs(imag(mu)) > 1e-10*max(abs(mu)))
    error('LatticeTowerMechanics:ComplexModalEigenvalue','Unexpected complex modal eigenvalue.');
end
[mu,order] = sort(real(mu),'descend'); V = real(V(:,order));
keep = find(mu > max(mu)*1e-12); keep = keep(1:min(k,numel(keep)));
if isempty(keep)
    error('LatticeTowerMechanics:NoFlexibleModes','No finite flexible eigenpairs found.');
end
mu = mu(keep); Phi = D*V(:,keep); lambda = 1./mu;
for j = 1:numel(mu)
    Phi(:,j) = Phi(:,j)/sqrt(Phi(:,j).'*Ma*Phi(:,j));
end
residual = zeros(numel(mu),1);
for j = 1:numel(mu)
    a = Ka*Phi(:,j); b = lambda(j)*Ma*Phi(:,j);
    residual(j) = norm(a-b)/max(realmin,norm(a)+norm(b));
end
if any(residual > 1e-7)
    error('LatticeTowerMechanics:ModalResidualFailure','Eigenpair residual exceeds 1e-7.');
end
modal.Frequencies_Hz = sqrt(lambda)/(2*pi);
modal.Eigenvalues_rad2_s2 = lambda;
modal.ReducedModes = zeros(size(K,1),numel(mu));
modal.ReducedModes(active,:) = Phi;
modal.RelativeEigenResiduals = residual;
modal.MassOrthogonalityError = norm(Phi.'*Ma*Phi-eye(numel(mu)),'fro');
modal.ActiveDofs = find(active);
modal.UnreportedOrMasslessModeCount = n-numel(mu);
end
