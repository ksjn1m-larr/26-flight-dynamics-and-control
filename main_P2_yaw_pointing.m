%% main_P2_yaw_pointing.m
%  Full pipeline for Problem 2: Yaw Pointing (lateral-directional, 5 states).
%
%  Run from project root:
%    addpath('src');  main_P2_yaw_pointing
%
% ── Design intent ──────────────────────────────────────────────────────────
%  Command psi_cmd (yaw attitude); simultaneously hold
%    beta = -psi_cmd  (sideslip tracks yaw -- "flat turn / nose pointing")
%    phi  = 0         (wings level, no bank)
%
% ── Eigenvalue placement ───────────────────────────────────────────────────
%  lambda(1,2) = -3 ± 3j  [dutch-roll mode, zeta=0.71, wn=4.24 rad/s]
%    -> beta=1, phi=0, p=0  (sideslip active; roll completely decoupled)
%  lambda(3)   = -5        [roll-subsidence mode, real]
%    -> phi=1, psi=0, beta=0  (pure roll; no yaw or sideslip coupling)
%  lambda(4,5) = -1 ± 1j  [yaw-pointing mode, zeta=0.71, wn=1.41 rad/s]
%    -> phi=0, psi=1, beta=-1  (yaw tracks command; beta = -psi, no bank)
%
% ── Desired eigenvectors (Vdes) ────────────────────────────────────────────
%  Rows = states [phi, psi, beta, p, r];  columns = modes 1..5
%  0   = decouple    1 = normalise    NaN = don't care
%
%  Vdes(:,1:2) [dutch-roll]     phi=0, beta=1, p=0,  psi=NaN, r=NaN
%  Vdes(:,3)   [roll-subsid.]   phi=1, psi=0, beta=0, p=NaN,  r=NaN
%  Vdes(:,4:5) [yaw-pointing]   phi=0, psi=1, beta=-1, p=NaN, r=NaN
% ──────────────────────────────────────────────────────────────────────────

clear; close all;
addpath('src');

%% 1 ── Load plant data
[~, P2] = flight_data();
A = P2.A;   B = P2.B;   C = P2.C;
n = size(A,1);   m = size(B,2);   p = size(C,1);

fprintf('\n====  P2: Yaw Pointing  ====\n');

%% 2 ── Open-loop analysis
fprintf('\n-- Open-loop eigenvalues --\n');
ol_eigs = eig(A);
for i = 1:n
    fprintf('  lambda_%d = %+.4f %+.4fj\n', i, real(ol_eigs(i)), imag(ol_eigs(i)));
end
if any(real(ol_eigs) > 0)
    fprintf('  ** System has UNSTABLE open-loop mode(s) **\n');
end

fprintf('\n-- Controllability check --\n');
r_ctrl = rank(ctrb(A,B));
fprintf('  rank(ctrb) = %d / %d  ->  ', r_ctrl, n);
if r_ctrl == n
    fprintf('FULLY CONTROLLABLE\n');
else
    error('System not fully controllable; eigenstructure assignment not possible.');
end

%% 3 ── Design parameters
% ── Desired closed-loop eigenvalues ───────────────────────────────────────
lambda = [ -2+3j;   % dutch-roll (1) -- complex pair
           -2-3j;   % dutch-roll (2)
           -5;      % roll subsidence (real)
           -1+1j;   % yaw pointing (4) -- complex pair
           -1-1j ]; % yaw pointing (5)

% ── Desired eigenvectors  (rows: phi, psi, beta, p, r) ───────────────────
%         DR1    DR2   Roll  Yaw1  Yaw2
Vdes = [  NaN      NaN      1     0     0  ;  % phi
          NaN      NaN      0     1     1  ;  % psi
          1      1      0    -1    -1  ;  % beta
          NaN     NaN  NaN   NaN   NaN;  % p
          NaN    NaN    NaN   NaN   NaN]; % r  (don't care)

% ── Sylvester robust-optimisation knobs (Lecture 19 NLP) ─────────────────
%  J(H) = a1*kappa(V) + a2*||K||_F + a3*sum_i||Di vi - Di vi_des||^2
%  Raise a3 to protect decoupling; raise a1 to push robustness (smaller kappa).
syl_opts.optimize = true;
syl_opts.weights  = [10, 0, 50];   % [a1 a2 a3]
syl_opts.maxiter  = 5000;

%% 4 ── Eigenstructure assignment (both methods)
fprintf('\n-- Running esa_nullspace ...\n');
[K_ns,  V_ns,  W_ns,  info_ns ] = esa_nullspace (A, B, lambda, Vdes);

fprintf('-- Running esa_sylvester (baseline + NLP robust optimisation) ...\n');
[K_syl, V_syl, H_syl, info_syl] = esa_sylvester (A, B, lambda, Vdes, syl_opts);
fprintf('   Sylvester NLP: kappa(V) %.3f -> %.3f,  J %.3f -> %.3f,  proj err %.2e -> %.2e\n', ...
        info_syl.kappa0_norm, info_syl.kappa_norm, ...
        info_syl.J0, info_syl.J, info_syl.proj_err0, info_syl.proj_err);

fprintf('\nK_ns  (null-space):\n');   disp(K_ns);
fprintf('K_syl (Sylvester):\n');      disp(K_syl);

% ── Verify eigenvalue placement ──────────────────────────────────────────
fprintf('-- Closed-loop eigenvalues --\n');
cl_eigs_ns  = sort(eig(A - B*K_ns));
cl_eigs_syl = sort(eig(A - B*K_syl));
lambda_s    = sort(lambda);

for i = 1:n
    err_ns  = abs(cl_eigs_ns(i)  - lambda_s(i));
    err_syl = abs(cl_eigs_syl(i) - lambda_s(i));
    fprintf('  desired %+.4f%+.4fj  |  NS %+.4f%+.4fj (err %.1e)  |  Syl %+.4f%+.4fj (err %.1e)\n', ...
        real(lambda_s(i)), imag(lambda_s(i)), ...
        real(cl_eigs_ns(i)), imag(cl_eigs_ns(i)), err_ns, ...
        real(cl_eigs_syl(i)),imag(cl_eigs_syl(i)),err_syl);
end

disp(info_ns.kappa);
assert(max(abs(cl_eigs_ns  - lambda_s)) < 1e-4, 'K_ns  eigenvalue placement failed');
assert(max(abs(cl_eigs_syl - lambda_s)) < 1e-4, 'K_syl eigenvalue placement failed');
fprintf('  Eigenvalue placement verified (both methods).\n');

%% 5 ── Feed-forward gain
N_ns  = feedforward_gain(A, B, C, K_ns);
N_syl = feedforward_gain(A, B, C, K_syl);

%% 6 ── Simulate  (psi_cmd = 10 deg)
psi_cmd = 10 * pi/180;   % [rad]
% r = [beta_cmd; phi_cmd; psi_cmd] = [-psi_cmd; 0; psi_cmd]
r      = [-psi_cmd; 0; psi_cmd];
t_span = [0, 20];

fprintf('\n-- Simulating (psi_cmd = 10 deg) ...\n');
[t, y_ns,  x_ns,  u_ns ] = simulate_pointing(A, B, C, K_ns,  N_ns,  r, t_span);
[~, y_syl, x_syl, u_syl] = simulate_pointing(A, B, C, K_syl, N_syl, r, t_span);

%% 7 ── Plots
if ~exist('results','dir'), mkdir('results'); end

% Unit-conversion helpers
% P2 outputs: [beta(rad), phi(rad), psi(rad)]
out_scale  = [180/pi, 180/pi, 180/pi];
out_units  = {'deg', 'deg', 'deg'};
out_labels = P2.output_names;

% P2 states: [phi(rad), psi(rad), beta(rad), p(rad/s), r(rad/s)]
st_scale  = [180/pi, 180/pi, 180/pi, 180/pi, 180/pi];
st_units  = {'deg', 'deg', 'deg', 'deg/s', 'deg/s'};
st_labels = P2.state_names;

% P2 inputs: [delta_w(rad), delta_r(rad), delta_s(N)]
in_scale  = [180/pi, 180/pi, 1];
in_units  = {'deg', 'deg', 'N'};
in_labels = P2.input_names;

r_plot = r .* out_scale(:);

% ── Performance outputs y(t) ─────────────────────────────────────────────
figure('Name','P2 Performance Outputs','NumberTitle','off','Position',[100 100 800 600]);
for i = 1:p
    subplot(p,1,i);
    hold on;
    plot(t, y_ns(:,i)  * out_scale(i), 'b',   'LineWidth', 1.5);
    plot(t, y_syl(:,i) * out_scale(i), 'r--', 'LineWidth', 1.5);
    yline(r_plot(i), 'k:', 'LineWidth', 1.2);
    ylabel(sprintf('%s (%s)', out_labels{i}, out_units{i}));
    if i == 1, legend('Null-space','Sylvester','Command','Location','best'); end
    grid on;  box on;
end
xlabel('Time (s)');
sgtitle('P2 Yaw Pointing — Performance Outputs');
saveas(gcf, 'results/P2_outputs.png');

% ── Control surfaces ─────────────────────────────────────────────────────
figure('Name','P2 Control Surfaces','NumberTitle','off','Position',[100 100 800 600]);
for i = 1:m
    subplot(m,1,i);
    hold on;
    plot(t, u_ns(:,i)  * in_scale(i), 'b',   'LineWidth', 1.5);
    plot(t, u_syl(:,i) * in_scale(i), 'r--', 'LineWidth', 1.5);
    ylabel(sprintf('%s (%s)', in_labels{i}, in_units{i}));
    if i == 1, legend('Null-space','Sylvester','Location','best'); end
    grid on;  box on;
end
xlabel('Time (s)');
sgtitle('P2 Yaw Pointing — Control Surfaces');
saveas(gcf, 'results/P2_controls.png');

% ── States ────────────────────────────────────────────────────────────────
figure('Name','P2 States','NumberTitle','off','Position',[100 100 800 800]);
for i = 1:n
    subplot(n,1,i);
    hold on;
    plot(t, x_ns(:,i)  * st_scale(i), 'b',   'LineWidth', 1.5);
    plot(t, x_syl(:,i) * st_scale(i), 'r--', 'LineWidth', 1.5);
    ylabel(sprintf('%s (%s)', st_labels{i}, st_units{i}));
    if i == 1, legend('Null-space','Sylvester','Location','best'); end
    grid on;  box on;
end
xlabel('Time (s)');
sgtitle('P2 Yaw Pointing — States');
saveas(gcf, 'results/P2_states.png');

%% 8 ── Comparison
compare_methods(A, B, K_ns, K_syl, V_ns, V_syl, lambda, 'P2 Yaw Pointing', info_syl);

fprintf('P2 complete.  Figures saved to results/\n');