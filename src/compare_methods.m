function compare_methods(A, B, K_ns, K_syl, V_ns, V_syl, lambda, problem_name, info_syl)
%COMPARE_METHODS  Compare null-space vs Sylvester (baseline + NLP-optimised).
%
%  compare_methods(A, B, K_ns, K_syl, V_ns, V_syl, lambda, problem_name)
%  compare_methods(..., info_syl)
%
%  When info_syl (the struct returned by esa_sylvester) is supplied, the
%  comparison distinguishes the Sylvester BASELINE gain (hard target matching,
%  K0 -- mathematically equivalent to the null-space method) from the
%  NLP-OPTIMISED gain (K_syl, which trades some decoupling for a smaller
%  kappa(V) and hence better robustness, per Lecture 19).
%
%  Reports:
%    1. Equivalence  : norm(K_ns - K0)             (validates the theory)
%    2. Conditioning : scale-invariant kappa(V) for NS / Syl-baseline / Syl-opt
%    3. Eigenvalues  : achieved vs desired (placement is exact for any H)
%    4. Robustness   : random +/-10% perturbation sweep of A

has_info = (nargin >= 9) && ~isempty(info_syl) && isfield(info_syl, 'K0');

fprintf('\n%s\n', repmat('=', 1, 64));
fprintf('  Comparison: %s\n', problem_name);
fprintf('%s\n', repmat('=', 1, 64));

% ── 1. Gain difference / equivalence ─────────────────────────────────────
if has_info
    K0 = info_syl.K0;
    fprintf('\n  Equivalence (null-space vs Sylvester BASELINE hard-matching):\n');
    fprintf('    norm(K_ns - K0, ''fro'')       = %.4e   (should be ~tolerance)\n', ...
            norm(K_ns - K0, 'fro'));
    fprintf('    relative diff               = %.4e\n', ...
            norm(K_ns - K0, 'fro') / (norm(K_ns, 'fro') + eps));
    fprintf('\n  Effect of NLP optimisation (Sylvester baseline vs optimised):\n');
    fprintf('    norm(K0 - K_syl_opt, ''fro'')  = %.4e   (nonzero: eigvecs reshaped)\n', ...
            norm(K0 - K_syl, 'fro'));
else
    fprintf('\n  norm(K_ns - K_syl, ''fro'')      = %.4e\n', norm(K_ns - K_syl, 'fro'));
    fprintf('  relative diff                 = %.4e\n', ...
            norm(K_ns - K_syl, 'fro') / (norm(K_ns, 'fro') + eps));
end

% ── 2. Conditioning (scale-invariant kappa(V)) ───────────────────────────
fprintf('\n  Modal conditioning  kappa(V)  (unit-norm columns):\n');
fprintf('    null-space            = %10.4f\n', modal_cond(V_ns));
if has_info
    fprintf('    Sylvester (baseline)  = %10.4f\n', modal_cond(info_syl.V0));
    fprintf('    Sylvester (optimised) = %10.4f   <-- NLP target\n', modal_cond(V_syl));
    if isfield(info_syl, 'J0') && isfield(info_syl, 'J')
        fprintf('    NLP cost J: %.4f -> %.4f   (proj err %.2e -> %.2e)\n', ...
            info_syl.J0, info_syl.J, info_syl.proj_err0, info_syl.proj_err);
    end
else
    fprintf('    Sylvester             = %10.4f\n', modal_cond(V_syl));
end

% ── 3. Eigenvalue placement ──────────────────────────────────────────────
eigs_ns  = sort(eig(A - B*K_ns));
eigs_syl = sort(eig(A - B*K_syl));
lambda_s = sort(lambda);

fprintf('\n  Eigenvalue placement (desired | null-space | Sylvester-opt):\n');
for i = 1:numel(lambda_s)
    fprintf('    %+.4f %+.4fj  |  %+.4f %+.4fj  |  %+.4f %+.4fj\n', ...
        real(lambda_s(i)), imag(lambda_s(i)), ...
        real(eigs_ns(i)),  imag(eigs_ns(i)),  ...
        real(eigs_syl(i)), imag(eigs_syl(i)));
end
fprintf('    max placement error (NS)  = %.4e\n', max(abs(eigs_ns  - lambda_s)));
fprintf('    max placement error (Syl) = %.4e\n', max(abs(eigs_syl - lambda_s)));

% ── 4. Robustness sweep: random +/-10% perturbation of A ─────────────────
N_trials  = 200;
pert_frac = 0.10;
rng(42);                                   % reproducible
dA_all = cell(N_trials, 1);
for k = 1:N_trials
    dA_all{k} = pert_frac * A .* (2*rand(size(A)) - 1);
end

fprintf('\n  Robustness sweep (%d trials, +/-%.0f%% random perturbation on A):\n', ...
        N_trials, pert_frac*100);
report_robustness('null-space      ', K_ns,  A, B, dA_all);
if has_info
    report_robustness('Sylvester base  ', info_syl.K0, A, B, dA_all);
end
report_robustness('Sylvester opt   ', K_syl, A, B, dA_all);
fprintf('    (kappa(V) bound: smaller kappa -> eigenvalues migrate less under dA)\n');

% ── 5. Discussion notes ──────────────────────────────────────────────────
fprintf('\n  Key differences (Lecture 18 vs 19):\n');
fprintf('    Null-space : robust when lambda_i = open-loop pole (no singularity);\n');
fprintf('                 fragmented bases, no differentiable parameterisation.\n');
fprintf('    Sylvester  : v_i(h_i) differentiable -> enables the NLP that lowers\n');
fprintf('                 kappa(V) for robustness; singular if lambda_i hits a pole.\n');
fprintf('%s\n\n', repmat('=', 1, 64));

end


% =========================================================================
%  Local helpers
% =========================================================================

function kap = modal_cond(V)
%MODAL_COND  Condition number with columns normalised to unit 2-norm
%  (scale-invariant robustness proxy; eigenvector scaling is arbitrary).
cn           = sqrt(sum(abs(V).^2, 1));
cn(cn < eps) = eps;
kap          = cond(V ./ cn);
end


function report_robustness(label, K, A, B, dA_all)
%REPORT_ROBUSTNESS  Worst-case closed-loop Re(eig) over a perturbation set.
N_trials = numel(dA_all);
max_re   = zeros(N_trials, 1);
for k = 1:N_trials
    max_re(k) = max(real(eig(A + dA_all{k} - B*K)));
end
n_unstable = sum(max_re > 0);
fprintf('    %s: worst Re(eig) = %+.4f,  unstable = %d/%d\n', ...
        label, max(max_re), n_unstable, N_trials);
end
