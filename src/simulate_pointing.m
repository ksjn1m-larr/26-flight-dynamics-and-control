function [t, y, x, u_hist] = simulate_pointing(A, B, C, K, N, r, t_span, N_pts)
%SIMULATE_POINTING  Time response to a constant command r under u = -Kx + Nr.
%
%  [t, y, x, u_hist] = simulate_pointing(A, B, C, K, N, r, t_span)
%  [t, y, x, u_hist] = simulate_pointing(A, B, C, K, N, r, t_span, N_pts)
%
%  Inputs
%    A, B, C   : plant matrices
%    K         : m x n state-feedback gain
%    N         : m x p feed-forward gain
%    r         : p x 1 constant command vector
%    t_span    : [t0 tf]  simulation window (seconds)
%    N_pts     : number of time samples (default 1000)
%
%  Outputs
%    t      : N_pts x 1 time vector
%    y      : N_pts x p output history
%    x      : N_pts x n state history
%    u_hist : N_pts x m control history  u(t) = -K x(t) + N r

if nargin < 8, N_pts = 1000; end

n = size(A, 1);
r = r(:);          % ensure column vector

Acl = A - B*K;
Bcl = B * N;       % n x p

t = linspace(t_span(1), t_span(2), N_pts)';
x0 = zeros(n, 1);

% Simulate with lsim (Control System Toolbox); fall back to ode45 otherwise
p_cmd = length(r);
use_lsim = ~isempty(which('lsim'));

if use_lsim
    r_mat = repmat(r(:)', N_pts, 1);   % N_pts x p_cmd (constant command)
    sys   = ss(Acl, Bcl, C, zeros(size(C,1), p_cmd));
    [y, t, x] = lsim(sys, r_mat, t, x0);
else
    f = @(~, xv) Acl*xv + Bcl*r;
    opts = odeset('RelTol',1e-9,'AbsTol',1e-11);
    [t, x] = ode45(f, t_span, x0, opts);
    y = (C * x')';
    % re-interpolate onto uniform grid for consistency
    t_uni = linspace(t_span(1), t_span(2), N_pts)';
    x     = interp1(t, x, t_uni);
    y     = interp1(t, y, t_uni);
    t     = t_uni;
end

% Control input history
u_hist = (-K * x' + N * r * ones(1, length(t)))';   % N_pts x m

end
