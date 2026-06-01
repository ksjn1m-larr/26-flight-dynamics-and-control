clear; close all;
addpath('src');

%% 1. Specify the controlled system
%  States  x = [theta; u; w; q]         (rad, m/s, m/s, rad/s)
%  Inputs  u = [delta_c; delta_LF; F_thrust]  (rad, rad, N)
%  Outputs y = [theta; gamma; V_EL]     (rad, rad, m/s)

A = [   0        0        0        1;
    -32.1    -0.0822   0.0472  -19.7;
    -0.705  -0.0558  -1.68    898;
    0      -0.317e-2 0.0303  -0.253 ];

B = [   0        0        0;
    0.359   -0.0479   0.218e-2;
    -0.634   -2.007   -0.744e-4;
    0.527   -0.065   -0.484e-5 ];

C = [   1        0        0        0; 
    1        2.45e-5 -1.12e-3  0;       
    0        1        0.0219   0 ]; 

n = size(A,1); m = size(B,2); p = size(C,1);

fprintf('\n====  P1: Pitch Pointing  ====\n');

%% 2. Open loop analysis
fprintf('\n-- Open-loop eigenvalues --\n');
ol_eigs = eig(A);
for i = 1:n
    fprintf('  lambda_%d = %+.4f %+.4fj\n', i, real(ol_eigs(i)), imag(ol_eigs(i)));
end
if any(real(ol_eigs) > 0)
    fprintf('  ** System is OPEN-LOOP UNSTABLE (as expected for a high-performance aircraft) **\n');
end

fprintf('\n-- Controllability check --\n');
r_ctrl = rank(ctrb(A,B));
fprintf('  rank(ctrb) = %d / %d  ->  ', r_ctrl, n);
if r_ctrl == n
    fprintf('FULLY CONTROLLABLE\n');
else
    error('System not fully controllable; eigenstructure assignment not possible.');
end

%% 3. Design parameters (Mil standard 1979)
% ── Desired closed-loop eigenvalues ───────────────────────────────────────
lambda = [ -4+4j;   % fast pitch mode (1)
           -4-4j;   % fast pitch mode (2) -- conjugate
           -0.5+0.5j; % slow speed/path mode (3)
           -0.5-0.5j ];% slow speed/path mode (4) -- conjugate

N_eig = length(lambda);
% ── Desired eigenvectors  (rows: theta, u, w, q) ─────────────────────────
%         Mode1  Mode2  Mode3  Mode4
Vdes = [  1      1      0      0   ;    % theta
        0        0      1      1   ;    % u
        893      893      NaN    NaN   ;  % w
        NaN      NaN    0      0 ];     % q

% ── Sylvester robust-optimisation knobs ─────────────────
%  J(H) = a1*kappa(V) + a2*||K||_F + a3*sum_i||Di vi - Di vi_des||^2
syl_opts.weights  = [1, 0, 20];   % [a1 a2 a3]
syl_opts.maxiter  = 4000;

%% 4. Eigenstructure assignment - (1) Null space approach
fprintf('\n-- Running Eigenstructure assignment with null space approach ...\n');

V_raw = complex(zeros(n, N_eig));
W_raw = complex(zeros(m, N_eig));

for i = 1:N_eig
    li = lambda(i);

    % Construct the augmented system matrix
    Si = [li*eye(n)-A, B];
    Ni = null(Si);
    Nxi = Ni(1:n, :);
    Nui = Ni(n+1:end, :);

    % Extract the achievable eigenvector subspace
    vd                = Vdes(:,i);
    specified         = ~isnan(vd);
    Di                = eye(n);
    Di                = Di(specified,:);
    vd_specified      = vd(specified);

    % Apply least-squares projection to find the closest achievable
    % eigenvector
    pi = pinv(Di * Nxi) * vd_specified;
    V_raw(:, i) = Nxi*pi;
    W_raw(:, i) = Nui*pi;
end

% Calculate gain K
[V_ns, W_ns] = realify_modal(V_raw, W_raw);
% K = real(W / (C*V));
K_ns = real(W_ns / V_ns);
    
% Print gains
fprintf('\nK (null-space):\n')
disp(K_ns);

% Verify eigenvalue placement
fprintf('-- Closed-loop eigenvalues --\n');
% cl_eigs_null_space = sort(eig(A - B*K*C));
cl_eigs_null_space = sort(eig(A - B*K_ns));
lambda_s = sort(lambda);

for i = 1:n
    fprintf('  desired %+.4f%+.4fj  |  NS %+.4f%+.4fj \n', ...
        real(lambda_s(i)), imag(lambda_s(i)), ...
        real(cl_eigs_null_space(i)), imag(cl_eigs_null_space(i)));
    disp(V_ns(:,i));
end

%% 5. ss
fprintf('-- Running esa_sylvester (baseline + NLP robust optimisation) ...\n');
[K_syl, V_syl, H_syl, info_syl] = esa_sylvester (A, B, lambda, Vdes, syl_opts);
fprintf('   Sylvester NLP: kappa(V) %.3f -> %.3f,  J %.3f -> %.3f,  proj err %.2e -> %.2e\n', ...
    info_syl.kappa0_norm, info_syl.kappa_norm, ...
    info_syl.J0, info_syl.J, info_syl.proj_err0, info_syl.proj_err);

%% 5. Eigenstructure assignment - (2) Sylvester approach
% fprintf('\n-- Running Eigenstructure assignment with Sylvester approach ...\n');
% 
% % Initialization
% W0 = complex(zeros(m, N_eig));
% 
% for i = 1:N_eig
%     li = lambda(i);
% 
%     vd                = Vdes(:,i);
%     specified         = ~isnan(vd);
%     Di                = eye(n);
%     Di                = Di(specified,:);
%     Divd              = vd(specified);
% 
%     Mi            = -(li*eig(n) - A) \ B;
%     Li            = Mi(specified,:);
% 
%     W0(:,i) = pinv(Li)*Divd;
% end
% 
% % W0 = pinv(Li)*Divd;
% disp(W0);
% 
% Vraw = complex(zeros(n, N_eig));
% for i = 1:N_eig
%     vi = M{i} * W0(:,i);
%     Vraw(:, i) = vi;
% end
% 
% [V0, W0] = realify_modal(Vraw, W0);
% K0 = real(W0 / V0);
% kappa = cond(K0);
% 
% opts.maxiter = 4000;
% fmopts = optimset( ...
%     'Display', 'iter', ...
%     'MaxIter', opts.maxiter, ...
%     'MaxFunEvals', 20*opts.maxiter, ...
%     'TolFun', 1e-9, ...
%     'TolX', 1e-9);
% [popt, Jopt] = fminsearch(@cost, p0, fmopts);
% 
% function J = cost(p)
%     W = unpack(p);
%     [K, V, kappa, diff] = build(W);
%     J = w(1) * kappa + w(2) * norm(K, 'fro') + w(3) * diff;
% end
% 
% function [K, V, kappa, diff] = build(W)
%     Vraw = complex(zeros(n, N_eig));
%     diff = 0;
%     for i = 1:N_eig
%         Mi = -(li*eig(n) - A) \ B;
%         vd                = Vdes(:,i);
%         specified         = ~isnan(vd);
%         Divd              = vd(specified);
% 
%         vi = Mi * W(:,i);
%         dk = vi(specified) - Divd;
%         diff = diff + real(dk' * dk);
%     end
% 
%     [V, W] = realify_modal(Vraw, W);
%     K = real(W / V);
%     kappa = cond(V);
% end
% 
% function p = pack(W)
%     % Stack the FREE real parameters of H (respecting conjugacy).
%     p = zeros(0, 1);
%     for k = 1:N_eig
%         switch ptype(k)
%             case 0          % real eigenvalue -> real h_k (m params)
%                 p = [p; real(Hc(:, k))];                       %#ok<AGROW>
%             case 1          % lead of pair -> Re & Im of h_k (2m params)
%                 p = [p; real(Hc(:, k)); imag(Hc(:, k))];       %#ok<AGROW>
%                 % case 2 (trailing) is dependent: h = conj(lead), no params
%         end
%     end
% end
% 
% function Hc = unpack(p)
% Hc  = complex(zeros(m, N));
% idx = 1;
% for k = 1:N
%     switch ptype(k)
%         case 0
%             Hc(:, k) = p(idx:idx+m-1);          idx = idx + m;
%         case 1
%             re = p(idx:idx+m-1);                idx = idx + m;
%             im = p(idx:idx+m-1);                idx = idx + m;
%             Hc(:, k) = re + 1i*im;
%         case 2
%             Hc(:, k) = conj(Hc(:, k-1));
%     end
% end
% end

%% 5. Simulation

n = size(A, 1);

t_span = 0:0.01:15;
x0 = [5; 0; 0; 0];

% sys = ss(A-B*K*C, zeros(n, m), C, zeros(p, m));

sys = ss(A-B*K, zeros(n, m), C, zeros(p, m));
[y, t, x] = lsim(sys, zeros(m, length(t_span)), t_span, x0);

for i=1:p
    subplot(p,1,i);
    hold on;
    plot(t, y(:,i), 'b', 'LineWidth', 1.5);
    grid on; box on;
end