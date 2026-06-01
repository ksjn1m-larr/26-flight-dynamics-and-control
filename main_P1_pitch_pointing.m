%% main_P1_pitch_pointing.m
%  Full pipeline for Problem 1: Pitch Pointing (longitudinal, 4 states).
%
%  Run from project root:
%    addpath('src');  main_P1_pitch_pointing
%
% ── Design intent ──────────────────────────────────────────────────────────
%  Command theta_cmd (pitch attitude); simultaneously hold
%    gamma  = 0  (flight-path angle, no climb/descent)
%    V_EL   = 0  (speed perturbation, no acceleration)
%  i.e. the aircraft rotates about its own CG ("pitch pointing") without
%  changing its velocity vector.
%
% ── Eigenvalue placement ───────────────────────────────────────────────────
%  lambda(1,2) = -3 ± 3j   [fast pitch mode, zeta=0.71, wn=4.24 rad/s]
%    -> theta and q are active; u and w are DECOUPLED (pure attitude rotation)
%  lambda(3,4) = -1 ± 0.5j [slow speed/path mode, zeta=0.89, wn=1.12 rad/s]
%    -> u (speed) is active; w and q are SUPPRESSED (slow phugoid-like)
%
% ── Desired eigenvectors (Vdes) ────────────────────────────────────────────
%  Rows = states [theta, u, w, q];  columns = modes 1..4
%  0   = decouple this state from this mode
%  1   = normalise / make this state the reference entry
%  NaN = don't care (dropped from constraint system)
%
%  Vdes(:,1:2)  [pitch mode]  theta=1, u=0, w=0, q=NaN  (3 specs, m=3 DOF -> exact)
%  Vdes(:,3:4)  [speed mode]  theta=0, u=1, w=0, q=NaN  (3 specs, m=3 DOF -> exact)
% ──────────────────────────────────────────────────────────────────────────

clear; close all;
addpath('src');

%% 1 ── Load plant data
[P1, ~] = flight_data();
A = P1.A;   B = P1.B;   C = P1.C;
n = size(A,1);   m = size(B,2);   p = size(C,1);

fprintf('\n====  P1: Pitch Pointing  ====\n');

%% 2 ── Open-loop analysis
fprintf('\n-- Open-loop eigenvalues --\n');
[ol_eigvecs, ol_eigs] = eig(A);
disp(ol_eigvecs);
ol_eigs = diag(ol_eigs);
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

%% 3 ── Design parameters (edit these to tune the response)
% ── Desired closed-loop eigenvalues ───────────────────────────────────────
% lambda = [ -3+3j;   % fast pitch mode (1)
%            -3-3j;   % fast pitch mode (2) -- conjugate
%            -1+0.5j; % slow speed/path mode (3)
%            -1-0.5j ];% slow speed/path mode (4) -- conjugate
lambda = [ -2.1+2.14j;   % fast pitch mode (1)
    -2.1-2.14j;   % fast pitch mode (2) -- conjugate
    -0.02+0.1j; % slow speed/path mode (3)
    -0.02-0.1j ];% slow speed/path mode (4) -- conjugate

% ── Desired eigenvectors  (rows: theta, u, w, q) ─────────────────────────
%         Mode1  Mode2  Mode3  Mode4
Vdes = [  1      1      0      0   ;    % theta
          0      0      1      1   ;    % u
          0      0      NaN    NaN   ;  % w
          NaN    NaN    0      0 ];     % q

% ── Sylvester robust-optimisation knobs (Lecture 19 NLP) ─────────────────
%  J(H) = a1*kappa(V) + a2*||K||_F + a3*sum_i||Di vi - Di vi_des||^2
%  Raise a3 to protect decoupling; raise a1 to push robustness (smaller kappa).
syl_opts.optimize = true;
syl_opts.weights  = [1, 0, 100];   % [a1 a2 a3]
syl_opts.maxiter  = 4000;

%% 4 ── Eigenstructure assignment (both methods)
fprintf('\n-- Running esa_nullspace ...\n');
[K_ns,  V_ns,  W_ns,  info_ns ] = esa_nullspace (A, B, lambda, Vdes);

fprintf('-- Running esa_sylvester (baseline + NLP robust optimisation) ...\n');
[K_syl, V_syl, H_syl, info_syl] = esa_sylvester (A, B, lambda, Vdes, syl_opts);
fprintf('   Sylvester NLP: kappa(V) %.3f -> %.3f,  J %.3f -> %.3f,  proj err %.2e -> %.2e\n', ...
        info_syl.kappa0_norm, info_syl.kappa_norm, ...
        info_syl.J0, info_syl.J, info_syl.proj_err0, info_syl.proj_err);

% ── Print gains ──────────────────────────────────────────────────────────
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

assert(max(abs(cl_eigs_ns  - lambda_s)) < 1e-1, 'K_ns  eigenvalue placement failed');
assert(max(abs(cl_eigs_syl - lambda_s)) < 1e-1, 'K_syl eigenvalue placement failed');
fprintf('  Eigenvalue placement verified (both methods).\n');

%% 5 ── Feed-forward gain
N_ns  = feedforward_gain(A, B, C, K_ns);
N_syl = feedforward_gain(A, B, C, K_syl);

%% 6 ── Simulate  (theta_cmd = 5 deg, gamma = 0, V_EL = 0)
theta_cmd = 5 * pi/180;   % [rad]
r         = [theta_cmd; 0; 0];   % [theta_cmd; gamma_cmd=0; V_cmd=0]

% r = [0; 0; 100];
t_span    = [0, 100];

fprintf('\n-- Simulating (theta_cmd = 5 deg) ...\n');
[t, y_ns,  x_ns,  u_ns ] = simulate_pointing(A, B, C, K_ns,  N_ns,  r, t_span);
[~, y_syl, x_syl, u_syl] = simulate_pointing(A, B, C, K_syl, N_syl, r, t_span);

%% 7 ── Plots
if ~exist('results','dir'), mkdir('results'); end

% Unit-conversion helpers (angle states/outputs -> deg; velocities -> m/s)
% P1 outputs: [theta(rad), gamma(rad), V_EL(m/s)]
out_scale  = [180/pi, 180/pi, 1];
out_units  = {'deg', 'deg', 'm/s'};
out_labels = P1.output_names;

% P1 states: [theta(rad), u(m/s), w(m/s), q(rad/s)]
st_scale  = [180/pi, 1, 1, 180/pi];
st_units  = {'deg', 'm/s', 'm/s', 'deg/s'};
st_labels = P1.state_names;

% P1 inputs: [delta_c(rad), delta_LF(rad), F_thrust(N)]
in_scale  = [180/pi, 180/pi, 1];
in_units  = {'deg', 'deg', 'N'};
in_labels = P1.input_names;

% Commands in plot units
r_plot = r .* out_scale(:);

% ── Performance outputs y(t) ─────────────────────────────────────────────
figure('Name','P1 Performance Outputs','NumberTitle','off','Position',[100 100 800 600]);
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
sgtitle('P1 Pitch Pointing — Performance Outputs');
saveas(gcf, 'results/P1_outputs.png');

% ── Control-surface histories u(t) ───────────────────────────────────────
figure('Name','P1 Control Surfaces','NumberTitle','off','Position',[100 100 800 600]);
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
sgtitle('P1 Pitch Pointing — Control Surfaces');
saveas(gcf, 'results/P1_controls.png');

% ── State histories x(t) ─────────────────────────────────────────────────
figure('Name','P1 States','NumberTitle','off','Position',[100 100 800 700]);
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
sgtitle('P1 Pitch Pointing — States');
saveas(gcf, 'results/P1_states.png');

%% 8 ── Comparison
compare_methods(A, B, K_ns, K_syl, V_ns, V_syl, lambda, 'P1 Pitch Pointing', info_syl);

fprintf('P1 complete.  Figures saved to results/\n');