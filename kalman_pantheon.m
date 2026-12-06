%% Run options
rng(1);

%% Settings
root  = fileparts(mfilename('fullpath'));
traj_file = fullfile(root, 'Data', 'pantheon_sustainer.csv');
t_pad = 10;          % s
t_end = 55;          % s
dt    = 0.005;       % s (200 Hz)
g     = 9.81;

% AHRS mode: 'truth', 'teammate', 'teammate_padinit', 'none'
% q = [w; x; y; z], body to Earth, Earth z up
ahrs_mode   = 'teammate';
tilt_rail   = 5;     % deg
tilt_flight = 20;    % deg

% Gyro
gyro_sigma     = 0.0026;         % rad/s
gyro_bias_true = deg2rad(0.1);   % rad/s

% Sensors
icm_limit = 32*g;   icm_sigma = 1.0;   icm_every = 1;
bmi_limit = 24*g;   bmi_sigma = 1.0;   bmi_every = 1;
bmp_sigma = 3.0;    bmp_every = 4;     bmp_min_p = 30000;   % Pa
ms_sigma  = 3.0;    ms_every  = 4;

% True sensor errors
acc_bias_true = 0.1;     % m/s^2
icm_scale_err = 0.01;    % fraction
bmi_scale_err = -0.005;  % fraction
bmp_bias_true = 15;      % m
ms_bias_true  = -10;     % m

% Atmosphere (launch day)
h_pad_msl  = 1400;       % m
T_pad_true = 35;         % C
L_true     = 0.0065;     % K/m
T_pad_meas = 35;         % C

% Baro conversion: 'isa' or 'corrected'
baro_conv = 'corrected';
L_assumed = 0.0065;      % K/m

% Filter config
cfg.g                 = g;
cfg.dt                = dt;
cfg.sigma_j           = 100;     % m/s^3
cfg.q_acc_bias_pad    = 1e-3;    % (m/s^2)/sqrt(s)
cfg.q_acc_bias_flight = 0.1;     % (m/s^2)/sqrt(s)
cfg.q_baro_bias       = 0.1;     % m/sqrt(s)
cfg.R_icm = icm_sigma^2;   cfg.R_bmi = bmi_sigma^2;
cfg.R_bmp = bmp_sigma^2;   cfg.R_ms  = ms_sigma^2;
cfg.R_pad = 0.01;
cfg.v_trans_lo = 150;  cfg.v_trans_hi = 410;   % m/s
cfg.n_sigma = 3;  cfg.max_rej = 25;
cfg.P0 = [0.01, 0.001, 0.01, 1, 100, 100];

bmi_near_limit = 0.98;

%% Load truth
traj = readmatrix(traj_file, 'CommentStyle', '#');
traj = traj(traj(:,1) <= t_end, :);

t = -t_pad:dt:min(t_end, traj(end,1));
N = numel(t);
v_true = interp1(traj(:,1), traj(:,3), t, 'linear', 0);
a_true = interp1(traj(:,1), traj(:,4), t, 'linear', 0);
h_true = cumtrapz(t, v_true);

%% Attitude
tilt   = deg2rad(tilt_rail + (tilt_flight - tilt_rail) * min(max(t/20, 0), 1));
q_true = [cos(tilt/2); sin(tilt/2); zeros(1,N); zeros(1,N)];

%% Accelerometers (body frame)
f_body = zeros(3, N);
for k = 1:N
    if t(k) < 0
        f_body(:,k) = quat_to_rotm(q_true(:,k))' * [0; 0; g];    % on rail
    else
        f_body(:,k) = [0; 0; (a_true(k) + g) / cos(tilt(k))];   % axial
    end
end
bias_body = [0; 0; acc_bias_true];

f_icm = (1 + icm_scale_err) * f_body + bias_body + icm_sigma*randn(3, N);
f_icm = min(max(f_icm, -icm_limit), icm_limit);
f_bmi = (1 + bmi_scale_err) * f_body + bias_body + bmi_sigma*randn(3, N);
f_bmi = min(max(f_bmi, -bmi_limit), bmi_limit);

%% AHRS
switch ahrs_mode
    case 'truth'
        q_ahrs = q_true;

    case {'teammate', 'teammate_padinit'}
        gyro = zeros(3, N);
        gyro(1,:) = gradient(tilt, dt) + gyro_bias_true + gyro_sigma*randn(1, N);

        if strcmp(ahrs_mode, 'teammate_padinit')
            f_pad = mean(f_icm(:, t < 0), 2);   %#ok<UNRCH>
            tilt0 = atan2(f_pad(2), f_pad(3));
            q = [cos(tilt0/2); sin(tilt0/2); 0; 0];
        else
            q = [1; 0; 0; 0];
        end

        q_ahrs = zeros(4, N);
        q_ahrs(:,1) = q;
        for k = 2:N
            q = ahrs_update(q, gyro(:,k), dt);
            q_ahrs(:,k) = q;
        end

    case 'none'
        q_ahrs = repmat([1;0;0;0], 1, N);
end

%% Barometers
g0 = 9.80665;  Rgas = 287.05;
p_pad  = 101325 * (1 - h_pad_msl/44330)^5.255;
T0     = T_pad_true + 273.15;
p_true = p_pad * (1 - L_true*h_true/T0).^(g0/(Rgas*L_true));

h_baro = baro_alt(p_true, p_pad, baro_conv, T_pad_meas, L_assumed);
z_bmp  = h_baro + bmp_bias_true + bmp_sigma*randn(1, N);
z_bmp(p_true < bmp_min_p) = NaN;
z_ms   = h_baro + ms_bias_true  + ms_sigma*randn(1, N);

%% Filter inputs
idx = 1:N;
in.t       = t;
in.on_pad  = t < 0;
in.icm_new = mod(idx, icm_every) == 0;
in.bmi_new = mod(idx, bmi_every) == 0 & max(abs(f_bmi), [], 1) < bmi_near_limit*bmi_limit;
in.bmp_new = mod(idx, bmp_every) == 0 & ~isnan(z_bmp);
in.ms_new  = mod(idx, ms_every)  == 0;
in.f_icm = f_icm;   in.f_bmi = f_bmi;
in.z_bmp = z_bmp;   in.z_ms  = z_ms;
in.q     = q_ahrs;

%% Run
[est_d, ~,     ~,         ~,      dec_d] = run_filter(in, cfg, 'double');
[est_s, bound, p_min_eig, p_asym, dec_s] = run_filter(in, cfg, 'single');

%% Results
[~, i_apo] = max(h_true);
[~, i_lo]  = min(abs(t));
err = est_s(1,:) - h_true;
tilt_est = 2*atan2(q_ahrs(2,:), q_ahrs(1,:));

fprintf('AHRS: %s   baro: %s   L_true %.4f   scale err %.3f / %.3f\n', ...
        ahrs_mode, baro_conv, L_true, icm_scale_err, bmi_scale_err);
fprintf('apogee error: %+.1f m\n', err(i_apo));
fprintf('worst altitude error after liftoff: %.1f m\n', max(abs(err(t > 0))));
fprintf('baro conversion error at apogee: %+.1f m\n', h_baro(i_apo) - h_true(i_apo));
fprintf('attitude error at apogee: %+.1f deg\n', rad2deg(tilt_est(i_apo) - tilt(i_apo)));
fprintf('b_acc %+.3f m/s^2 (true %+.3f)\n', est_s(4,i_lo), acc_bias_true);
fprintf('b_bmp %+.1f m (true %+.1f)\n', est_s(5,i_lo), bmp_bias_true);
fprintf('b_ms  %+.1f m (true %+.1f)\n', est_s(6,i_lo), ms_bias_true);

same = all(dec_s == dec_d, 1);
d    = est_s(1,:) - est_d(1,:);
fprintf('\nsingle vs double\n');
fprintf('gate decision mismatches: %d of %d\n', sum(~same), N);
fprintf('max alt diff (all): %.4f m\n', max(abs(d)));
fprintf('max alt diff (matching gates, +/-0.5 s): %.4f m\n', max(abs(d(movmin(double(same), 201) > 0))));
fprintf('alt diff at apogee: %.4f m\n', d(i_apo));
fprintf('min eig(P): %.3g\n', min(p_min_eig(2:end)));
fprintf('max asym(P): %.3g\n', max(p_asym));

%% Export test vectors
z_bmp_out = z_bmp;  z_bmp_out(isnan(z_bmp_out)) = 0;
V = [t', in.on_pad', in.icm_new', f_icm', in.bmi_new', f_bmi', ...
     in.bmp_new', z_bmp_out', in.ms_new', z_ms', q_ahrs', est_s', dec_s'];
names = {'t', 'on_pad', 'icm_new', 'icm_x', 'icm_y', 'icm_z', ...
         'bmi_new', 'bmi_x', 'bmi_y', 'bmi_z', 'bmp_new', 'bmp_alt', 'ms_new', 'ms_alt', ...
         'qw', 'qx', 'qy', 'qz', 'h', 'v', 'a', 'b_acc', 'b_bmp', 'b_ms', ...
         'transonic', 'bmp_used', 'ms_used'};
writetable(array2table(V, 'VariableNames', names), fullfile(root, 'estimator_vectors.csv'));
fprintf('\nwrote estimator_vectors.csv (%d x %d)\n', N, numel(names));

%% Plots
figure; plot(t, err); hold on; plot(t, bound); plot(t, -bound);
xline(0, '--', 'liftoff');
legend('error', '+3\sigma', '-3\sigma'); title(['Altitude error (' ahrs_mode ', ' baro_conv ')']); xlabel('time (s)');

figure; plot(t, h_baro - h_true); xline(0, '--', 'liftoff');
title('Baro conversion error (m)'); xlabel('time (s)');

figure; plot(t, rad2deg(tilt), 'k', 'LineWidth', 2); hold on; plot(t, rad2deg(tilt_est));
xline(0, '--', 'liftoff');
legend('true', 'AHRS'); title('Tilt (deg)'); xlabel('time (s)');

figure;
subplot(3,1,1); plot(t, est_s(4,:)); yline(acc_bias_true, '--'); title('Accel bias (m/s^2)');
subplot(3,1,2); plot(t, est_s(5,:)); yline(bmp_bias_true, '--'); title('BMP581 bias (m)');
subplot(3,1,3); plot(t, est_s(6,:)); yline(ms_bias_true, '--'); title('MS5611 bias (m)');
xlabel('time (s)');

figure; plot(t, d); title('Altitude: single - double'); xlabel('time (s)'); ylabel('m');

%% Filter
function [est, bound, p_min_eig, p_asym, dec] = run_filter(in, cfg, precision)
    N  = numel(in.t);
    dt = cfg.dt;

    f_icm = cast(in.f_icm, precision);   f_bmi = cast(in.f_bmi, precision);
    z_bmp = cast(in.z_bmp, precision);   z_ms  = cast(in.z_ms,  precision);
    q_in  = cast(in.q,     precision);

    % x = [h; v; a; b_acc; b_bmp; b_ms]
    F = eye(6);
    F(1,2) = dt;  F(1,3) = dt^2/2;  F(2,3) = dt;
    G = [dt^3/6; dt^2/2; dt];
    Q = zeros(6);
    Q(1:3,1:3) = cfg.sigma_j^2 * (G*G');
    Q(5,5) = cfg.q_baro_bias^2 * dt;
    Q(6,6) = cfg.q_baro_bias^2 * dt;

    H_acc = [0 0 1 1 0 0];
    H_bmp = [1 0 0 0 1 0];
    H_ms  = [1 0 0 0 0 1];
    H_h   = [1 0 0 0 0 0];
    H_v   = [0 1 0 0 0 0];

    x = cast(zeros(6,1),   precision);
    P = cast(diag(cfg.P0), precision);
    F = cast(F, precision);
    Q = cast(Q, precision);
    n_rej_bmp = 0;  n_rej_ms = 0;

    est       = zeros(6, N);   est(:,1) = x;
    bound     = zeros(1, N);
    p_min_eig = zeros(1, N);
    p_asym    = zeros(1, N);
    dec       = zeros(3, N);   % [transonic; bmp_used; ms_used]

    for i = 2:N
        if in.on_pad(i)
            Q(4,4) = cfg.q_acc_bias_pad^2 * dt;
        else
            Q(4,4) = cfg.q_acc_bias_flight^2 * dt;
        end
        x = F * x;
        P = F*P*F' + Q;

        if in.icm_new(i)
            a_up = vertical_accel(f_icm(:,i), q_in(:,i), cfg.g);
            [x, P] = kf_update(x, P, a_up, H_acc, cfg.R_icm);
        end
        if in.bmi_new(i)
            a_up = vertical_accel(f_bmi(:,i), q_in(:,i), cfg.g);
            [x, P] = kf_update(x, P, a_up, H_acc, cfg.R_bmi);
        end

        if in.on_pad(i)
            [x, P] = kf_update(x, P, 0, H_h, cfg.R_pad);
            [x, P] = kf_update(x, P, 0, H_v, cfg.R_pad);
        end

        transonic = x(2) > cfg.v_trans_lo && x(2) < cfg.v_trans_hi;
        bmp_used = false;  ms_used = false;
        if in.bmp_new(i) && ~transonic
            [x, P, n_rej_bmp, bmp_used] = gated_update(x, P, z_bmp(i), H_bmp, cfg.R_bmp, cfg.n_sigma, n_rej_bmp, cfg.max_rej);
        end
        if in.ms_new(i) && ~transonic
            [x, P, n_rej_ms, ms_used] = gated_update(x, P, z_ms(i), H_ms, cfg.R_ms, cfg.n_sigma, n_rej_ms, cfg.max_rej);
        end

        est(:,i)     = x;
        dec(:,i)     = [transonic; bmp_used; ms_used];
        bound(i)     = 3*sqrt(P(1,1));
        p_min_eig(i) = min(eig(double(P)));
        p_asym(i)    = max(abs(P - P'), [], 'all');
    end
end

function [x, P] = kf_update(x, P, z, H, R)
    S = H*P*H' + R;
    K = (P*H')/S;
    x = x + K*(z - H*x);
    P = (eye(numel(x)) - K*H)*P;
end

function [x, P, n_rej, used] = gated_update(x, P, z, H, R, n_sigma, n_rej, max_rej)
    r = z - H*x;
    S = H*P*H' + R;
    used = abs(r) <= n_sigma*sqrt(S) || n_rej >= max_rej;
    if used
        [x, P] = kf_update(x, P, z, H, R);
        n_rej = 0;
    else
        n_rej = n_rej + 1;
    end
end

function a_up = vertical_accel(f_body, q, g)
    f_earth = quat_to_rotm(q) * f_body;
    a_up = f_earth(3) - g;
end

function R = quat_to_rotm(q)
    % body to Earth, q = [w; x; y; z]
    w = q(1); x = q(2); y = q(3); z = q(4);
    R = [1-2*(y^2+z^2),   2*(x*y-w*z),   2*(x*z+w*y);
           2*(x*y+w*z), 1-2*(x^2+z^2),   2*(y*z-w*x);
           2*(x*z-w*y),   2*(y*z+w*x), 1-2*(x^2+y^2)];
end

function h = baro_alt(p, p_pad, conv, T_pad_C, L)
    % altitude above the pad from pressure (Pa)
    switch conv
        case 'isa'
            h = 44330*(1 - (p/101325).^(1/5.255)) - 44330*(1 - (p_pad/101325).^(1/5.255));
        case 'corrected'
            T0 = T_pad_C + 273.15;
            h = T0/L * (1 - (p/p_pad).^(287.05*L/9.80665));
    end
end

%% Test harness
function q = ahrs_update(q, gyro, dt)
    % port of AHRS::update() gyro step
    w = q(1); x = q(2); y = q(3); z = q(4);
    gx = gyro(1); gy = gyro(2); gz = gyro(3);
    qdot = 0.5 * [ -x*gx - y*gy - z*gz;
                    w*gx + y*gz - z*gy;
                    w*gy - x*gz + z*gx;
                    w*gz + x*gy - y*gx ];
    q = q + qdot*dt;
    q = q / norm(q);
end