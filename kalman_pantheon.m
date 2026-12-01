%% Settings
root = currentProject().RootFolder;
traj_file = fullfile(root, 'Data', 'pantheon_sustainer.csv');
t_pad = 10;          % s on the pad before liftoff 
t_end = 55;          % s, just past apogee
dt    = 0.005;       % s, 200 Hz
g     = 9.81;

% --- AHRS ---
% 'truth'    = perfect attitude (best case)
% 'teammate' = AHRS algorithm (gyro integration, starts at identity)
% 'none'     = assume the rocket points straight up
ahrs_mode = 'teammate';
tilt_rail   = 5;     % deg, launch rail angle
tilt_flight = 20;    % deg, typical tilt in flight

% --- Gyro (used by AHRS) ---
gyro_sigma     = 0.0026;         % rad/s noise (BMI088, ~0.15 deg/s)
gyro_bias_true = deg2rad(0.1);   % rad/s, constant offset

% --- Accelerometers (in-flight noise, not datasheet) ---
icm_limit = 32*g;   icm_sigma = 1.0;   icm_every = 1;   % 200 Hz
bmi_limit = 24*g;   bmi_sigma = 1.0;   bmi_every = 1;   % 200 Hz

% --- Barometers ---
bmp_sigma = 3.0;   bmp_every = 4;   bmp_max_alt = 9144;  % 50 Hz, out of range above 30k ft
ms_sigma  = 3.0;   ms_every  = 4;                         % 50 Hz

% --- True sensor biases ---
acc_bias_true = 0.1;    % m/s^2, along the nose (about 0.01 g)
bmp_bias_true = 15;     % m
ms_bias_true  = -10;    % m

% --- Filter tuning ---
sigma_j     = 100;                    % jerk, m/s^3
q_acc_bias  = 1e-3;                   % accel bias drift, (m/s^2)/sqrt(s)
q_baro_bias = 0.05;                   % baro bias drift, m/sqrt(s)
R_icm = icm_sigma^2;   R_bmi = bmi_sigma^2;
R_bmp = bmp_sigma^2;   R_ms  = ms_sigma^2;
R_pad = 0.01;                         % pad pseudo-measurement (h = 0, v = 0)

% --- Gates ---
v_trans_lo = 150;  v_trans_hi = 410;  % baro transonic gate, m/s
n_sigma = 3;  max_rej = 25;           % baro innovation gate
bmi_near_limit = 0.98;                % skip BMI088 above 98% of range

%% Load truth (with a pad segment before liftoff)
traj = readmatrix(traj_file, 'CommentStyle', '#');
traj = traj(traj(:,1) <= t_end, :);

t = -t_pad:dt:t_end;                  % negative time = sitting on the pad
N = numel(t);
v_true = interp1(traj(:,1), traj(:,3), t, 'linear', 0);   % 0 before liftoff
a_true = interp1(traj(:,1), traj(:,4), t, 'linear', 0);
h_true = cumtrapz(t, v_true);

%% Fake attitude
tilt = deg2rad(tilt_rail + (tilt_flight - tilt_rail) * min(max(t/20, 0), 1));
q_true = [cos(tilt/2); sin(tilt/2); zeros(1,N); zeros(1,N)];   % tilt about body x

%% Fake accelerometers (body frame, with bias on the nose axis)
f_axial = (a_true + g) ./ cos(tilt);
f_body  = [zeros(1,N); zeros(1,N); f_axial];
bias_body = [0; 0; acc_bias_true];

f_icm = f_body + bias_body + icm_sigma*randn(3, N);
f_icm = min(max(f_icm, -icm_limit), icm_limit);
f_bmi = f_body + bias_body + bmi_sigma*randn(3, N);
f_bmi = min(max(f_bmi, -bmi_limit), bmi_limit);

%% AHRS input
switch ahrs_mode
    case 'truth'
        q_ahrs = q_true;

    case 'teammate'
        % fake gyro
        gyro = zeros(3, N);
        gyro(1,:) = gradient(tilt, dt) + gyro_bias_true + gyro_sigma*randn(1, N);

        % run the AHRS: reset() once, then update() every step
        q_ahrs = zeros(4, N);
        q = [1; 0; 0; 0];
        q_ahrs(:,1) = q;
        for k = 2:N
            q = ahrs_update(q, gyro(:,k), dt);
            q_ahrs(:,k) = q;
        end

    case 'none'
        q_ahrs = repmat([1;0;0;0], 1, N);
end

%% Fake barometers (with biases)
z_bmp = h_true + bmp_bias_true + bmp_sigma*randn(1, N);
z_bmp(h_true > bmp_max_alt) = NaN;
z_ms  = h_true + ms_bias_true + ms_sigma*randn(1, N);

%% Filter setup: x = [h; v; a; b_acc; b_bmp; b_ms]
F = eye(6);
F(1,2) = dt;  F(1,3) = dt^2/2;  F(2,3) = dt;   

G = [dt^3/6; dt^2/2; dt];
Q = zeros(6);
Q(1:3,1:3) = sigma_j^2 * (G*G');
Q(4,4) = q_acc_bias^2 * dt;
Q(5,5) = q_baro_bias^2 * dt;
Q(6,6) = q_baro_bias^2 * dt;

H_acc = [0 0 1 1 0 0];    % reads a + b_acc
H_bmp = [1 0 0 0 1 0];    % reads h + b_bmp
H_ms  = [1 0 0 0 0 1];    % reads h + b_ms
H_h   = [1 0 0 0 0 0];    % pad: h = 0
H_v   = [0 1 0 0 0 0];    % pad: v = 0

x = zeros(6, 1);
P = diag([0.01, 0.001, 0.01, 1, 100, 100]);   % sure about h, v, a on the pads
n_rej_bmp = 0;  n_rej_ms = 0;

est   = zeros(6, N);   est(:,1) = x;
bound = zeros(1, N);

%% Filter loop
for i = 2:N
    % predict
    x = F * x;
    P = F*P*F' + Q;

    % accelerometers (rotated into the Earth frame)
    if mod(i, icm_every) == 0
        a_up = vertical_accel(f_icm(:,i), q_ahrs(:,i), g);
        [x, P] = kf_update(x, P, a_up, H_acc, R_icm);
    end
    if mod(i, bmi_every) == 0 && max(abs(f_bmi(:,i))) < bmi_near_limit*bmi_limit
        a_up = vertical_accel(f_bmi(:,i), q_ahrs(:,i), g);
        [x, P] = kf_update(x, P, a_up, H_acc, R_bmi);
    end

    % pad: the rocket isn't moving 
    if t(i) < 0
        [x, P] = kf_update(x, P, 0, H_h, R_pad);
        [x, P] = kf_update(x, P, 0, H_v, R_pad);
    end

    % barometers
    transonic = x(2) > v_trans_lo && x(2) < v_trans_hi;
    if mod(i, bmp_every) == 0 && ~isnan(z_bmp(i)) && ~transonic
        [x, P, n_rej_bmp] = gated_update(x, P, z_bmp(i), H_bmp, R_bmp, n_sigma, n_rej_bmp, max_rej);
    end
    if mod(i, ms_every) == 0 && ~transonic
        [x, P, n_rej_ms] = gated_update(x, P, z_ms(i), H_ms, R_ms, n_sigma, n_rej_ms, max_rej);
    end

    est(:,i) = x;
    bound(i) = 3*sqrt(P(1,1));
end

%% Results
[~, i_apo] = max(h_true);
[~, i_lo]  = min(abs(t));          % liftoff (t = 0)
err = est(1,:) - h_true;
tilt_est = 2*atan2(q_ahrs(2,:), q_ahrs(1,:));   % tilt angle from the quaternion

fprintf('AHRS mode: %s\n', ahrs_mode);
fprintf('apogee error: %+.1f m\n', err(i_apo));
fprintf('worst altitude error after liftoff: %.1f m\n', max(abs(err(t > 0))));
fprintf('attitude error at apogee: %+.1f deg\n', rad2deg(tilt_est(i_apo) - tilt(i_apo)));
fprintf('learned at liftoff:  b_acc %+.3f m/s^2 (true %+.3f)\n', est(4,i_lo), acc_bias_true);
fprintf('                     b_bmp %+.1f m     (true %+.1f)\n', est(5,i_lo), bmp_bias_true);
fprintf('                     b_ms  %+.1f m     (true %+.1f)\n', est(6,i_lo), ms_bias_true);

figure; plot(t, err); hold on; plot(t, bound); plot(t, -bound);
xline(0, '--', 'liftoff');
legend('error', '+3\sigma', '-3\sigma'); title(['Altitude error (' ahrs_mode ')']); xlabel('time (s)');

figure; plot(t, rad2deg(tilt), 'k', 'LineWidth', 2); hold on; plot(t, rad2deg(tilt_est));
xline(0, '--', 'liftoff');
legend('true tilt', 'AHRS tilt'); title('Tilt from vertical (deg)'); xlabel('time (s)');

figure;
subplot(3,1,1); plot(t, est(4,:)); yline(acc_bias_true, '--'); title('Accel bias (m/s^2)');
subplot(3,1,2); plot(t, est(5,:)); yline(bmp_bias_true, '--'); title('BMP581 bias (m)');
subplot(3,1,3); plot(t, est(6,:)); yline(ms_bias_true, '--'); title('MS5611 bias (m)');
xlabel('time (s)');

%% Functions
function [x, P] = kf_update(x, P, z, H, R)
    S = H*P*H' + R;
    K = (P*H')/S;
    x = x + K*(z - H*x);
    P = (eye(numel(x)) - K*H)*P;
end

function [x, P, n_rej] = gated_update(x, P, z, H, R, n_sigma, n_rej, max_rej)
    r = z - H*x;
    S = H*P*H' + R;
    if abs(r) <= n_sigma*sqrt(S) || n_rej >= max_rej
        [x, P] = kf_update(x, P, z, H, R);
        n_rej = 0;
    else
        n_rej = n_rej + 1;
    end
end

function a_up = vertical_accel(f_body, q, g)
    % Rotate a body-frame accel reading into the Earth frame
    f_earth = quat_to_rotm(q) * f_body;
    a_up = f_earth(3) - g;
end

function R = quat_to_rotm(q)
    % Rotation matrix for a body 
    w = q(1); x = q(2); y = q(3); z = q(4);
    R = [1-2*(y^2+z^2),   2*(x*y-w*z),   2*(x*z+w*y);
           2*(x*y+w*z), 1-2*(x^2+z^2),   2*(y*z-w*x);
           2*(x*z-w*y),   2*(y*z+w*x), 1-2*(x^2+y^2)];
end

function q = ahrs_update(q, gyro, dt)
    % Direct port of the AHRS::update() gyro step
    w = q(1); x = q(2); y = q(3); z = q(4);
    gx = gyro(1); gy = gyro(2); gz = gyro(3);
    qdot = 0.5 * [ -x*gx - y*gy - z*gz;
                    w*gx + y*gz - z*gy;
                    w*gy - x*gz + z*gx;
                    w*gz + x*gy - y*gx ];
    q = q + qdot*dt;
    q = q / norm(q);                           % normalizeQuaternion()
    % computeGravityAndMagneticError() placeholder
end