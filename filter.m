graphics_toolkit('gnuplot');
setenv('GNUTERM', 'x11');
clear; clc;

fid = fopen('sim_data.txt', 'r');
if fid == -1
    error('Could not open sim_data.txt');
end
headers = strsplit(strtrim(fgetl(fid)));
headers = headers(~cellfun('isempty', headers));
fclose(fid);

data = dlmread('sim_data.txt', '', 1, 0);
[t, idx] = unique(data(:, 1), 'stable');
data = data(idx, :);

idx_col = @(name) find(strcmpi(headers, name), 1);

hw_ro = [data(:, idx_col('V(r1)')) data(:, idx_col('V(r2)')) data(:, idx_col('V(r3)'))];
vlive = [data(:, idx_col('V(v_live1)')) data(:, idx_col('V(v_live2)')) data(:, idx_col('V(v_live3)'))];
touch = data(:, idx_col('V(touch)'));

c_px = idx_col('V(posx)');
has_posx = ~isempty(c_px);
if has_posx
    truex = data(:, c_px);
else
    truex = nan(size(t));
end

dt    = 0.018;
t_uni = (t(1):dt:t(end))';
N     = length(t_uni);

hw_u    = interp1(t, hw_ro, t_uni, 'linear');
vlive_u = interp1(t, vlive, t_uni, 'linear');
touch_u = interp1(t, touch, t_uni, 'nearest');
truex_u = interp1(t, truex, t_uni, 'nearest');

% 3-Tap causal median pre-filter (to remove impulsive switching noise)
vlive_med = vlive_u;
for k = 3:N
    vlive_med(k, :) = median(vlive_u(k-2:k, :), 1);
end

% 2-state kalman filter
F = [1 dt; 0 1];        % state transition matrix [position; velocity]
H = [1 0];              % measurement matrix
Q = diag([1e-6, 2e-5]); % process noise cov()
R_meas = (0.015)^2;     % measurement noise variance (15 mV std)

x_est = zeros(2, 3);
x_est(1, :) = vlive_med(1, :);
P = repmat(diag([1e-3, 1e-2]), [1, 1, 3]);

base_out   = zeros(N, 3);
base_out(1, :) = vlive_med(1, :);
signal_out = zeros(N, 3);

thresh_on = 0.105;
thresh_off = 0.055;
rel_jump = 0.12;
touched = false(1, 3);
settle_cnt = zeros(1, 3);

x_coords = [0 10 20];
x_pred = nan(N, 1);

for k = 2:N
    % Step A: Kalman Predict
    x_pred_k = F * x_est;
    P_pred_k = zeros(2, 2, 3);
    for ch = 1:3
        P_pred_k(:, :, ch) = F * P(:, :, ch) * F' + Q;
    end
    
    % Step B: Touch / Release Detection (Drop threshold OR upward edge jump)
    innov = vlive_med(k, :) - x_pred_k(1, :);
    step  = vlive_med(k, :) - vlive_med(k-1, :);
    
    for ch = 1:3
        if ~touched(ch) && (-innov(ch) > thresh_on)
            touched(ch)    = true;
            settle_cnt(ch) = 0;
        elseif touched(ch) && ((step(ch) > rel_jump) || (-innov(ch) < thresh_off))
            touched(ch)    = false;
            settle_cnt(ch) = 3;   % Wait 3 frames (54 ms) for RC envelope to finish rising
        end
    end
    
    % Step C: Spatial Common-Mode Reference (Settled untouched channels)
    untouched_chs = find(~touched & (settle_cnt == 0) & (-innov < 0.025));
    
    for ch = 1:3
        if settle_cnt(ch) > 0
            % Snap baseline position during post-lift RC recovery; hold velocity steady
            x_est(1, ch)   = max(x_pred_k(1, ch), vlive_med(k, ch));
            x_est(2, ch)   = x_pred_k(2, ch);
            P(:, :, ch)    = P_pred_k(:, :, ch);
            settle_cnt(ch) = settle_cnt(ch) - 1;
            
        elseif ~touched(ch) && (-innov(ch) < 0.025)
            % Cleanly idle -> Full Kalman Measurement Update
            z_k = vlive_med(k, ch);
            y_k = z_k - H * x_pred_k(:, ch);
            S_k = H * P_pred_k(:, :, ch) * H' + R_meas;
            K_k = (P_pred_k(:, :, ch) * H') / S_k;
            
            x_est(:, ch) = x_pred_k(:, ch) + K_k * y_k;
            P(:, :, ch)  = (eye(2) - K_k * H) * P_pred_k(:, :, ch);
            
        elseif ~isempty(untouched_chs)
            % Touched, but neighbor sensor is idle -> Share common-mode drift velocity
            v_cm = mean(x_est(2, untouched_chs));
            x_est(1, ch) = x_pred_k(1, ch);
            x_est(2, ch) = 0.85 * x_pred_k(2, ch) + 0.15 * v_cm;
            P(:, :, ch)  = P_pred_k(:, :, ch);
            
        else
            % All channels touched -> Pure Kalman Kinematic Coasting (K = 0)
            x_est(:, ch) = x_pred_k(:, ch);
            P(:, :, ch)  = P_pred_k(:, :, ch);
        end
        
        base_out(k, ch) = x_est(1, ch);
    end
    
    diff_v = base_out(k, :) - vlive_u(k, :);
    active_sig = diff_v .* (touched & (diff_v > thresh_on));
    signal_out(k, :) = active_sig;
    
    if sum(active_sig) > thresh_on
        clean_w   = active_sig .* (active_sig >= 0.15 * max(active_sig));
        x_pred(k) = sum(x_coords .* clean_w) / sum(clean_w);
    end
end

% Print Performance Summary
active = touch_u > 0.5;
fprintf('--- Kalman Touch Controller Performance ---\n');
fprintf('Touch Detection Uptime : %.1f%%\n', 100 * mean(sum(signal_out(active, :), 2) > thresh_on));
fprintf('Final Estimated Drift  : %.4f V/s\n', mean(x_est(2, :)));
if has_posx
    fprintf('Finger Position RMSE   : %.2f mm\n', sqrt(mean((x_pred(active) - truex_u(active)).^2, 'omitnan')));
end

% Main Plot (fig1): Channel 2 Before vs. After
figure(1);
plot(t_uni, hw_u(:, 2), '--r', 'LineWidth', 1.5); hold on;
plot(t_uni, signal_out(:, 2), '-b', 'LineWidth', 2);
title('Channel 2: Circuit-Only (Red) vs. Kalman Baseline Filter (Blue)');
xlabel('Time (s)'); ylabel('Signal (V)');
legend('Circuit-Only (R2)', 'Kalman Filter Output'); grid on;
print(1, 'fig1_channel2.png', '-dpng', '-r200');

% Finger Placement Plot (fig2): 1D Centroid Prediction
figure(2);
if has_posx
    plot(t_uni, truex_u, ':k', 'LineWidth', 1.8); hold on;
end
plot(t_uni, x_pred, '-b', 'LineWidth', 2.2);
title('Finger Placement Prediction (1D Centroid)');
xlabel('Time (s)'); ylabel('Position X (mm)'); ylim([-2 22]);
if has_posx
    legend('True POSX', 'Predicted Position');
else
    legend('Predicted Position (mm)');
end
grid on;
print(2, 'fig2_position.png', '-dpng', '-r200');
