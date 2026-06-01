function [K, V, H, info] = esa_sylvester(A, B, lambda, Vdes, opts)
%ESA_SYLVESTER  Robust eigenstructure assignment via the Sylvester equation +
%               Nonlinear Programming optimisation of H  (Lecture 19).
%
%  [K, V, H, info] = esa_sylvester(A, B, lambda, Vdes)
%  [K, V, H, info] = esa_sylvester(A, B, lambda, Vdes, opts)
%
%  Theory (Lecture 19)
%  -------------------
%    Sylvester eqn        :  A V - V Lambda = B H ,   H = K V ,  K = H V^{-1}
%    Achievable eigvec    :  v_i = -(lambda_i I - A)^{-1} B h_i  =  M_i h_i
%    Hard target matching :  h_i = pinv(D_i M_i) (D_i v_i^d)        (baseline H0)
%
%    KEY PROPERTY: for ANY choice of H, column i of (A - B K) V equals
%    lambda_i v_i, so the closed-loop EIGENVALUES are placed EXACTLY regardless
%    of H.  The free parameters in H therefore only reshape the EIGENVECTORS,
%    which is what governs decoupling and robustness (the kappa(V) bound).
%
%    Robust EAR (Lecture 19): instead of using the hard-matching H0 directly,
%    we exploit the remaining MIMO degrees of freedom and minimise
%
%       J(H) = a1*kappa(V(H)) + a2*||K(H)||_F
%                            + a3 * sum_i || D_i v_i(H) - D_i v_i^d ||_2^2
%
%    via gradient-free Nonlinear Programming (fminsearch, base MATLAB), started
%    from H0.  a1 buys robustness (smaller kappa), a2 limits control effort,
%    a3 protects the desired modal decoupling.  Raising a3 -> recovers H0.
%
%  Inputs
%    A, B, lambda, Vdes : as in esa_nullspace (Vdes uses NaN = "don't care")
%    opts (optional) struct:
%       .optimize : run the NLP (default true).  false -> baseline H0 only.
%       .weights  : [a1 a2 a3]  (default [1, 0, 20])
%       .maxiter  : fminsearch iteration cap (default 4000)
%       .verbose  : 'iter' display from fminsearch (default false)
%
%  Outputs
%    K, V, H : real gain, realified eigenvector matrix, parameter matrix
%    info    : struct with
%       achieved_eigs, kappa, kappa_norm, proj_err, J, optimized,
%       and the BASELINE counterparts H0, K0, V0, kappa0, kappa0_norm,
%       proj_err0, J0  (K0 is the hard-matching gain, equivalent to null-space).
%
%  Note on the SINGULARITY TRAP: if a desired lambda_i coincides with an
%  open-loop pole, (lambda_i I - A) is singular and M_i blows up.  The code
%  warns; use esa_nullspace for that mode (Lecture 19, slide 8).

if nargin < 5, opts = struct(); end
if ~isfield(opts, 'optimize'), opts.optimize = true;      end
if ~isfield(opts, 'weights'),  opts.weights  = [1, 0, 20]; end
if ~isfield(opts, 'maxiter'),  opts.maxiter  = 4000;       end
if ~isfield(opts, 'verbose'),  opts.verbose  = false;      end

[n, m]  = size(B);
N       = numel(lambda);
lambda  = lambda(:);
w       = opts.weights;
ol_eigs = eig(A);

% ── Precompute M_i = -(lambda_i I - A)^{-1} B  (constant: lambda fixed) ────
M = cell(N, 1);
for i = 1:N
    li = lambda(i);
    dist = min(abs(ol_eigs - li));
    if dist < 1e-6
        warning('esa_sylvester:singularityTrap', ...
            ['lambda(%d) = %.4g%+.4gj is within %.1e of an open-loop pole ' ...
             '(singularity trap); use esa_nullspace for this mode.'], ...
            i, real(li), imag(li), dist);
    end
    M{i} = -(li*eye(n) - A) \ B;
end

% ── Desired-spec selectors (drop NaN "don't care" rows) ───────────────────
spec = cell(N, 1);   Dvd = cell(N, 1);
for i = 1:N
    s        = ~isnan(Vdes(:, i));
    spec{i}  = s;
    Dvd{i}   = Vdes(s, i);
end

% ── Conjugate-pair classification for real parameterisation of H ──────────
%    ptype: 0 = real eigenvalue, 1 = lead of conj-pair, 2 = trailing (= conj)
ptype = zeros(N, 1);
i = 1;
while i <= N
    if abs(imag(lambda(i))) < 1e-9
        ptype(i) = 0;  i = i + 1;
    else
        if i+1 <= N && abs(lambda(i+1) - conj(lambda(i))) < 1e-9
            ptype(i) = 1;  ptype(i+1) = 2;  i = i + 2;
        else
            error('esa_sylvester:noConjugate', ...
                  'Complex lambda(%d) has no adjacent conjugate partner.', i);
        end
    end
end

% ── Baseline hard-matching H0  (== null-space result, used to initialise) ──
H0 = complex(zeros(m, N));
for i = 1:N
    Li        = M{i}(spec{i}, :);        % = D_i M_i
    H0(:, i)  = pinv(Li) * Dvd{i};
end
[K0, V0, kap0, kap0n, perr0] = build(H0);
J0 = w(1)*kap0n + w(2)*norm(K0, 'fro') + w(3)*perr0;

info.weights     = w;
info.H0          = H0;
info.K0          = K0;
info.V0          = V0;
info.kappa0      = kap0;
info.kappa0_norm = kap0n;
info.proj_err0   = perr0;
info.J0          = J0;

% ── Option: return baseline only (no optimisation) ────────────────────────
if ~opts.optimize
    K = K0;  V = V0;  H = H0;
    info.achieved_eigs = sort(eig(A - B*K));
    info.kappa         = kap0;
    info.kappa_norm    = kap0n;
    info.proj_err      = perr0;
    info.J             = J0;
    info.optimized     = false;
    return;
end

% ── Nonlinear Programming: minimise J(H) (Nelder-Mead, base MATLAB) ───────
p0 = pack(H0);
if opts.verbose, dispmode = 'iter'; else, dispmode = 'off'; end
fmopts = optimset('Display',     dispmode, ...
                  'MaxIter',      opts.maxiter, ...
                  'MaxFunEvals',  20*opts.maxiter, ...
                  'TolFun',       1e-9, ...
                  'TolX',         1e-9);
[popt, Jopt] = fminsearch(@costp, p0, fmopts);

% ── Recover optimised solution ────────────────────────────────────────────
H = unpack(popt);
[K, V, kap, kapn, perr] = build(H);

info.achieved_eigs = sort(eig(A - B*K));
info.kappa         = kap;
info.kappa_norm    = kapn;
info.proj_err      = perr;
info.J             = Jopt;
info.optimized     = true;

im_frac = max(abs(imag(K(:)))) / (norm(K, 'fro') + eps);
if im_frac > 1e-6
    warning('esa_sylvester: K has non-negligible imaginary part (frac = %.2e)', im_frac);
end

% =====================================================================
%  Nested helpers (share A, B, M, lambda, spec, Dvd, ptype, m, n, N, w)
% =====================================================================

    function J = costp(p)
        Hc = unpack(p);
        [Kc, Vc, ~, kapnc, perrc] = build(Hc);
        if ~all(isfinite(Vc(:))) || rcond(Vc) < 1e-13 || ~isfinite(kapnc)
            J = 1e12;  return;       % reject singular / ill-posed V
        end
        J = w(1)*kapnc + w(2)*norm(Kc, 'fro') + w(3)*perrc;
    end

    function [Kr, Vr, kap, kapn, perr] = build(Hc)
        % Map parameter matrix H -> eigenvectors, gain, conditioning, error.
        Vraw = complex(zeros(n, N));
        perr = 0;
        for k = 1:N
            vk         = M{k} * Hc(:, k);
            Vraw(:, k) = vk;
            dk         = vk(spec{k}) - Dvd{k};   % decoupling residual
            perr       = perr + real(dk' * dk);
        end
        [Vr, Hr] = realify_modal(Vraw, Hc);
        Kr  = real(Hr / Vr);
        kap = cond(Vr);
        % Scale-invariant modal conditioning (unit-norm columns) -> the
        % meaningful kappa(V) robustness proxy independent of eigvec scaling.
        cn          = sqrt(sum(abs(Vr).^2, 1));
        cn(cn < eps) = eps;
        kapn        = cond(Vr ./ cn);
    end

    function p = pack(Hc)
        % Stack the FREE real parameters of H (respecting conjugacy).
        p = zeros(0, 1);
        for k = 1:N
            switch ptype(k)
                case 0          % real eigenvalue -> real h_k (m params)
                    p = [p; real(Hc(:, k))];                       %#ok<AGROW>
                case 1          % lead of pair -> Re & Im of h_k (2m params)
                    p = [p; real(Hc(:, k)); imag(Hc(:, k))];       %#ok<AGROW>
                % case 2 (trailing) is dependent: h = conj(lead), no params
            end
        end
    end

    function Hc = unpack(p)
        Hc  = complex(zeros(m, N));
        idx = 1;
        for k = 1:N
            switch ptype(k)
                case 0
                    Hc(:, k) = p(idx:idx+m-1);          idx = idx + m;
                case 1
                    re = p(idx:idx+m-1);                idx = idx + m;
                    im = p(idx:idx+m-1);                idx = idx + m;
                    Hc(:, k) = re + 1i*im;
                case 2
                    Hc(:, k) = conj(Hc(:, k-1));
            end
        end
    end

end
