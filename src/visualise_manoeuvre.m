function visualise_manoeuvre(t, x, y, state_names, output_names, manoeuvre, save_path)
%VISUALISE_MANOEUVRE  Animated aircraft silhouette for pitch or yaw pointing.
%
%  visualise_manoeuvre(t, x, y, state_names, output_names, manoeuvre, save_path)
%
%  Inputs
%    t            : N x 1 time vector  (s)
%    x            : N x n_states       (rad or m/s per state definition)
%    y            : N x p_outputs      (rad or m/s per output definition)
%    state_names  : 1 x n cell of state labels  (displayed in title)
%    output_names : 1 x p cell of output labels  (displayed in HUD)
%    manoeuvre    : 'pitch' -> side-view (P1), rotates by theta = x(:,1)
%                   'yaw'   -> top-down view (P2), rotates by psi = x(:,2)
%    save_path    : ''  = display only
%                   path string = also save animated GIF (Image Processing Toolbox)
%
%  Coordinate conventions
%    Side view (P1)  : +x = nose/forward, +y = up.  +theta = nose-up (CCW).
%    Top-down (P2)   : +x = nose/forward, +y = port (left).  +psi = CCW (left turn).
%    Velocity direction (P2): vel_dir = psi + beta.
%      At steady state psi=psi_cmd, beta=-psi_cmd -> vel_dir=0 (path stays fixed).

if nargin < 7, save_path = ''; end
is_pitch = strcmpi(manoeuvre, 'pitch');
save_gif = ~isempty(save_path);

% ── Subsample to ~50 ms animation intervals ───────────────────────────────
dt_anim = 0.05;
step    = max(1, round(dt_anim / mean(diff(t))));
ii      = 1:step:numel(t);
t_a     = t(ii);
x_a     = x(ii, :);
y_a     = y(ii, :);
N_a     = numel(t_a);

% ── Aircraft polygon definitions ──────────────────────────────────────────
if is_pitch
    [parts, ax_lim] = make_side_view();
else
    [parts, ax_lim] = make_top_view();
end
n_parts = numel(parts);

% ── Figure and axes ───────────────────────────────────────────────────────
fig = figure('Name',        ['Aircraft ' manoeuvre ' pointing animation'], ...
             'NumberTitle', 'off', ...
             'Color',       'w', ...
             'Position',    [130 130 680 560]);
ax  = axes('Parent', fig);
set(ax, 'Color', [0.93 0.97 1.00]);
hold(ax, 'on');
axis(ax, 'equal');
axis(ax, ax_lim);
grid(ax, 'on');
box(ax, 'on');
ax.GridAlpha = 0.18;

if is_pitch
    xlabel(ax, 'Horizontal  [fuselage lengths]');
    ylabel(ax, 'Vertical  [fuselage lengths]');
    plot(ax, [ax_lim(1) ax_lim(2)], [0 0], '--', ...
         'Color', [0.55 0.55 0.55], 'LineWidth', 0.9, 'HandleVisibility', 'off');
else
    xlabel(ax, 'Forward X  [fuselage lengths]');
    ylabel(ax, 'Lateral Y  (port +)  [fuselage lengths]');
    plot(ax, [ax_lim(1) ax_lim(2)], [0 0], '--', ...
         'Color', [0.55 0.55 0.55], 'LineWidth', 0.9, 'HandleVisibility', 'off');
    plot(ax, [0 0], [ax_lim(3) ax_lim(4)], '--', ...
         'Color', [0.55 0.55 0.55], 'LineWidth', 0.9, 'HandleVisibility', 'off');
end

% ── Aircraft patch objects (initial position) ─────────────────────────────
h_parts = gobjects(n_parts, 1);
for j = 1:n_parts
    h_parts(j) = patch(ax, ...
        'XData',     parts{j}.x, ...
        'YData',     parts{j}.y, ...
        'FaceColor', parts{j}.fc, ...
        'EdgeColor', parts{j}.ec, ...
        'LineWidth',  0.8);
end

% ── Velocity vector arrow (quiver, scale=0 -> data-unit length) ───────────
Lv    = 0.52;
h_vel = quiver(ax, 0, 0, Lv, 0, 0, ...
    'Color',       [0.04 0.68 0.12], ...
    'LineWidth',   2.2, ...
    'MaxHeadSize', 0.55, ...
    'DisplayName', 'Velocity vector');

% ── Sideslip arc (yaw mode only) ──────────────────────────────────────────
h_arc = plot(ax, NaN, NaN, '-', ...
    'Color',       [0.72 0.08 0.72], ...
    'LineWidth',   2.0, ...
    'DisplayName', '\beta (sideslip arc)');

% ── HUD text box (top-left corner, fixed axes position) ───────────────────
hud_x = ax_lim(1) + 0.03*(ax_lim(2) - ax_lim(1));
hud_y = ax_lim(4) - 0.03*(ax_lim(4) - ax_lim(3));
h_hud = text(ax, hud_x, hud_y, '', ...
    'FontSize',              8.0, ...
    'FontName',              'Courier New', ...
    'Interpreter',           'none', ...
    'BackgroundColor',       [1.0 1.0 1.0 0.82], ...
    'EdgeColor',             [0.38 0.38 0.38], ...
    'VerticalAlignment',     'top', ...
    'HorizontalAlignment',   'left', ...
    'Margin',                3);
h_title = title(ax, '', 'FontSize', 10);

% ── Legend ────────────────────────────────────────────────────────────────
if is_pitch
    legend(ax, [h_parts(end), h_vel], ...
        {'Aircraft', 'Velocity vector'}, ...
        'Location', 'southeast', 'FontSize', 8);
else
    legend(ax, [h_parts(end), h_vel, h_arc], ...
        {'Aircraft', 'Velocity vector', '\beta (sideslip arc)'}, ...
        'Location', 'southeast', 'FontSize', 8);
end

% ── GIF setup ─────────────────────────────────────────────────────────────
if save_gif
    [gif_dir, ~, ~] = fileparts(save_path);
    if ~isempty(gif_dir) && ~exist(gif_dir, 'dir'), mkdir(gif_dir); end
    if isempty(which('rgb2ind'))
        warning('visualise_manoeuvre: Image Processing Toolbox not found; GIF saving skipped.');
        save_gif = false;
    end
end

% ── Main animation loop ───────────────────────────────────────────────────
for k = 1:N_a

    if ~ishandle(fig), break; end   % user closed window

    tk = t_a(k);

    if is_pitch
        % P1 state layout: [theta(1), u(2), w(3), q(4)]
        % P1 output layout: [theta(1), gamma(2), V_EL(3)]
        theta = x_a(k, 1);   % pitch attitude  [rad]
        gamma = y_a(k, 2);   % flight-path angle [rad]

        % Rotate silhouette by theta
        for j = 1:n_parts
            [xr, yr] = rot2(parts{j}.x, parts{j}.y, theta);
            set(h_parts(j), 'XData', xr, 'YData', yr);
        end

        % Velocity vector at angle gamma from horizontal
        set(h_vel, 'XData', 0, 'YData', 0, ...
                   'UData', Lv*cos(gamma), 'VData', Lv*sin(gamma));
        set(h_arc, 'XData', NaN, 'YData', NaN);

        % Title
        set(h_title, 'String', ...
            sprintf('Pitch Pointing  |  t = %.2f s  |  \\theta = %.2f\\circ', ...
                    tk, theta*180/pi));

        % HUD: first two outputs angular, third is m/s
        set(h_hud, 'String', { ...
            sprintf('%-8s = %+7.3f deg', output_names{1}, y_a(k,1)*180/pi), ...
            sprintf('%-8s = %+7.3f deg', output_names{2}, y_a(k,2)*180/pi), ...
            sprintf('%-8s = %+7.4f m/s', output_names{3}, y_a(k,3))});

    else
        % P2 state layout: [phi(1), psi(2), beta(3), p(4), r(5)]
        % P2 output layout: [beta(1), phi(2), psi(3)]
        phi  = x_a(k, 1);   % bank angle  [rad]  (not shown; noted in HUD)
        psi  = x_a(k, 2);   % yaw/heading [rad]
        beta = x_a(k, 3);   % sideslip    [rad]

        % Rotate silhouette by psi (heading angle)
        for j = 1:n_parts
            [xr, yr] = rot2(parts{j}.x, parts{j}.y, psi);
            set(h_parts(j), 'XData', xr, 'YData', yr);
        end

        % Velocity vector direction: vel_dir = psi + beta
        % (flat-turn identity: at ss psi=psi_cmd, beta=-psi_cmd => vel_dir=0)
        vel_dir = psi + beta;
        set(h_vel, 'XData', 0, 'YData', 0, ...
                   'UData', Lv*cos(vel_dir), 'VData', Lv*sin(vel_dir));

        % Sideslip arc from velocity direction to nose direction
        if abs(beta) > 0.002   % only when |beta| > ~0.1 deg
            r_arc  = 0.37;
            n_arc  = max(3, round(abs(beta) * 300));   % more points for large arcs
            th_arc = linspace(vel_dir, psi, n_arc);
            set(h_arc, 'XData', r_arc*cos(th_arc), 'YData', r_arc*sin(th_arc));
        else
            set(h_arc, 'XData', NaN, 'YData', NaN);
        end

        % Title
        set(h_title, 'String', ...
            sprintf('Yaw Pointing  |  t = %.2f s  |  \\psi = %.2f\\circ', ...
                    tk, psi*180/pi));

        % HUD: all three outputs angular
        set(h_hud, 'String', { ...
            sprintf('%-8s = %+7.3f deg', output_names{1}, y_a(k,1)*180/pi), ...
            sprintf('%-8s = %+7.3f deg', output_names{2}, y_a(k,2)*180/pi), ...
            sprintf('%-8s = %+7.3f deg', output_names{3}, y_a(k,3)*180/pi)});
    end

    drawnow limitrate;

    % GIF frame capture
    if save_gif
        frame        = getframe(fig);
        im           = frame2im(frame);
        [imind, cm]  = rgb2ind(im, 256);
        if k == 1
            imwrite(imind, cm, save_path, 'gif', ...
                    'Loopcount', inf, 'DelayTime', dt_anim);
        else
            imwrite(imind, cm, save_path, 'gif', ...
                    'WriteMode', 'append', 'DelayTime', dt_anim);
        end
    end

end  % animation loop

end  % visualise_manoeuvre


% =========================================================================
% Local helper functions
% =========================================================================

function [xr, yr] = rot2(x, y, angle)
%ROT2  Rotate 2-D polygon counterclockwise by angle (radians) about origin.
c = cos(angle);  s = sin(angle);
xr = c*x - s*y;
yr = s*x + c*y;
end


function [parts, ax_lim] = make_side_view()
%MAKE_SIDE_VIEW  Side-view silhouette.  +x = nose, +y = up.
%  Coordinates normalised so fuselage length ≈ 0.90 (nose at +0.46, tail at -0.44).

grey = [0.25 0.25 0.25];
blue = [0.58 0.80 0.95];
edge = [0.10 0.10 0.10];

% Fuselage: 8-vertex streamlined profile (nose right, upper/lower symmetry)
xf = [ 0.46,  0.33,  0.27, -0.31, -0.44, -0.31,  0.25,  0.33];
yf = [ 0.00,  0.028, 0.056, 0.056,  0.00, -0.056, -0.056, -0.028];

% Main wing: thin swept slab at mid-body (from side, chord is visible)
xw = [ 0.13,  0.13, -0.12, -0.12];
yw = [-0.056, 0.056, 0.056, -0.056];

% Horizontal tail: smaller slab at rear
xht = [-0.27, -0.27, -0.41, -0.41];
yht = [-0.056, 0.056, 0.056, -0.056];

% Vertical tail fin: right triangle above fuselage at rear
xvt = [-0.29, -0.43, -0.43];
yvt = [ 0.056, 0.056, 0.20];

% Order matters: fuselage drawn last so it overlaps wings at root
parts = { ...
    struct('x', xw,  'y', yw,  'fc', blue, 'ec', edge), ...
    struct('x', xht, 'y', yht, 'fc', blue, 'ec', edge), ...
    struct('x', xvt, 'y', yvt, 'fc', blue, 'ec', edge), ...
    struct('x', xf,  'y', yf,  'fc', grey, 'ec', edge)  ...
};

ax_lim = [-1.25  1.25  -0.52  0.52];
end


function [parts, ax_lim] = make_top_view()
%MAKE_TOP_VIEW  Top-down silhouette.  +x = nose, +y = port (left).
%  Wingspan (tip-to-tip) = 1.0 unit (±0.50 in y).

grey = [0.25 0.25 0.25];
blue = [0.58 0.80 0.95];
edge = [0.10 0.10 0.10];

% Fuselage: 8-vertex streamlined, thin in y
xf = [ 0.46,  0.33,  0.27, -0.31, -0.44, -0.31,  0.25,  0.33];
yf = [ 0.00,  0.025, 0.043, 0.043,  0.00, -0.043, -0.043, -0.025];

% Port wing (y > 0, swept leading edge)
xlw = [ 0.15,  0.043, -0.12, -0.16];
ylw = [ 0.043, 0.50,   0.50,  0.043];

% Starboard wing (y < 0, mirror of port)
xrw = xlw;
yrw = -ylw;

% Port horizontal tail
xlht = [-0.28, -0.30, -0.42, -0.40];
ylht = [ 0.043, 0.043, 0.215, 0.155];

% Starboard horizontal tail (mirror)
xrht = xlht;
yrht = -ylht;

% Order: wings/tails first, fuselage last (on top)
parts = { ...
    struct('x', xlw,  'y', ylw,  'fc', blue, 'ec', edge), ...
    struct('x', xrw,  'y', yrw,  'fc', blue, 'ec', edge), ...
    struct('x', xlht, 'y', ylht, 'fc', blue, 'ec', edge), ...
    struct('x', xrht, 'y', yrht, 'fc', blue, 'ec', edge), ...
    struct('x', xf,   'y', yf,   'fc', grey, 'ec', edge)  ...
};

ax_lim = [-1.10  1.10  -0.83  0.83];
end
