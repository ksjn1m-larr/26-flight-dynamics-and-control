function [P1, P2] = flight_data()
%FLIGHT_DATA  Plant data for pitch-pointing (P1) and yaw-pointing (P2).
%
%  [P1, P2] = flight_data()
%
%  Each struct has fields:  A, B, C, state_names, input_names, output_names.

% ── P1: Longitudinal (pitch pointing) ──────────────────────────────────────
%  States  x = [theta; u; w; q]         (rad, m/s, m/s, rad/s)
%  Inputs  u = [delta_c; delta_LF; F_thrust]  (rad, rad, N)
%  Outputs y = [theta; gamma; V_EL]     (rad, rad, m/s)

P1.A = [   0        0        0        1;
         -32.1    -0.0822   0.0472  -19.7;
          -0.705  -0.0558  -1.68    898;
           0      -0.317e-2 0.0303  -0.253 ];

P1.B = [   0        0        0;
           0.359   -0.0479   0.218e-2;
          -0.634   -2.007   -0.744e-4;
           0.527   -0.065   -0.484e-5 ];

P1.C = [   1        0        0        0;        % theta
           1        2.45e-5 -1.12e-3  0;        % gamma (flight-path angle)
           0        1        0.0219   0 ];       % V_EL (velocity perturbation)

P1.state_names  = {'theta','u','w','q'};
P1.input_names  = {'delta_c','delta_LF','F_thrust'};
P1.output_names = {'theta','gamma','V_{EL}'};

% ── P2: Lateral-directional (yaw pointing) ─────────────────────────────────
%  States  x = [phi; psi; beta; p; r]   (rad, rad, rad, rad/s, rad/s)
%  Inputs  u = [delta_w; delta_r; delta_s]  (rad, rad, N)
%  Outputs y = [beta; phi; psi]          (rad, rad, rad)

P2.A = [ 0          0   0           1            0.002591;
         0          0   0           0            1;
         0.0634136  0  -0.428757    0.00281098  -0.99507;
         0          0  -12.0621    -4.87384      1.09841;
         0          0   6.37457    -0.202993    -0.390207 ];

P2.B = [ 0          0           0;
         0          0           0;
         0          0.00123365  0.0069746;
         2.07524    0.0269759  -0.00636638;
         0.0397057 -0.0863931  -0.00867571 ];

P2.C = [ 0 0 1 0 0;      % beta
         1 0 0 0 0;      % phi
         0 1 0 0 0 ];    % psi

P2.state_names  = {'phi','psi','beta','p','r'};
P2.input_names  = {'delta_w','delta_r','delta_s'};
P2.output_names = {'beta','phi','psi'};

end
