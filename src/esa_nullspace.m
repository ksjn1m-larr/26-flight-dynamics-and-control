function [K, V, W, info] = esa_nullspace(A, B, lambda, Vdes)
%ESA_NULLSPACE  Eigenstructure assignment via Null Space method (Lecture 18).
%
%  [K, V, W, info] = esa_nullspace(A, B, lambda, Vdes)
%
%  Inputs
%    A      : n x n plant matrix
%    B      : n x m input matrix
%    lambda : n x 1 vector of desired closed-loop eigenvalues
%             (complex pairs must appear consecutively: lam, conj(lam))
%    Vdes   : n x n matrix of desired eigenvectors (one column per eigenvalue)
%             NaN entries are "don't care" and are excluded from the constraint
%
%  Outputs
%    K    : m x n real state-feedback gain  (u = -K x)
%    V    : n x n realified eigenvector matrix
%    W    : m x n realified "input-eigenvector" matrix  (W = K V)
%    info : struct with fields
%             achieved_eigs : sorted closed-loop eigenvalues of (A - B K)
%             kappa         : condition number cond(V)

[n, m] = size(B);
N_eig  = length(lambda);

V_raw = complex(zeros(n, N_eig));
W_raw = complex(zeros(m, N_eig));

for i = 1:N_eig
    li = lambda(i);

    % Step 3: build S(lambda_i) = [lambda_i*I - A, B]   (n x n+m)
    S = [li*eye(n) - A, B];

    % Step 4: null-space basis  N_i  of size (n+m) x m
    Ni  = null(S);
    Nxi = Ni(1:n,   :);   % n x dim_null
    Nui = Ni(n+1:end, :); % m x dim_null

    % Steps 5-7: project desired eigenvector onto achievable subspace
    vd        = Vdes(:, i);
    specified = ~isnan(vd);               % logical mask of constrained rows
    Di        = eye(n);
    Di        = Di(specified, :);         % selector matrix (k x n)
    vd_spec   = vd(specified);            % k x 1 (possibly complex if desired)

    % p_i = pinv(Di Nxi) * Di vd   (Moore-Penrose, handles over/under-det.)
    pi = pinv(Di * Nxi) * vd_spec;

    % Steps 8: assemble achieved eigenvector and input weight
    V_raw(:, i) = Nxi * pi;
    W_raw(:, i) = Nui * pi;
end

% Step 9: realify complex conjugate pairs, then K = W / V
[V, W] = realify_modal(V_raw, W_raw);

K = real(W / V);

im_frac = max(abs(imag(K(:)))) / (norm(K,'fro') + eps);
if im_frac > 1e-6
    warning('esa_nullspace: K has non-negligible imaginary part (frac = %.2e)', im_frac);
end

% Diagnostics
info.achieved_eigs = sort(eig(A - B*K));
info.kappa         = cond(V);

end
