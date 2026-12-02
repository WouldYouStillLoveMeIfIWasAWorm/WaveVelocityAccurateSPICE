clc;
clear variables;
close all;

% --- 1. Transmission Line Parameters ---
R_total = 0;
C_total = 1e-12;
L_total = 2.5e-9;
l = 1e-3;

R = R_total / l;
L = L_total / l;
C = C_total / l;

% Phase velocity and frequency
vp = 1 / sqrt(L * C);
f = 1e9;
tflight = l/vp;

Z_intrinsic = sqrtm((R + 2i*pi*f*L) / (2i*pi*f*C));
disp(['Intrinsic Impedance Z0 = ', num2str(real(Z_intrinsic)), ' + ', num2str(imag(Z_intrinsic)), 'i Ohms']);

% --- 2. Grid & Time Discretization ---
n_sec = 30;
dz = l / n_sec;
dt = dz / (vp);
time = 0:dt:1/f;
n_t = length(time);

voltage = zeros(n_sec + 1, n_t); 
current = zeros(n_sec, n_t);

% Terminal Resistances
Rs = 0;
Rl = inf;

% --- 3. Source Waveform (1D Vector Fix) ---
Vs = zeros(1, n_t);
tedge = dt;
tcycle = 1/f;
fracduty = tflight/tcycle;

for i = 1:1/(dt*f)
    t_val = time(i);
    if mod(t_val, tcycle) <= tedge
        Vs(i) = mod(t_val, tcycle) / tedge;
    elseif mod(t_val, tcycle) <= tcycle*fracduty
        Vs(i) = 1.0;
    elseif mod(t_val, tcycle) <= tcycle*fracduty + tedge
        Vs(i) = (tcycle*fracduty + tedge - mod(t_val, tcycle)) / tedge;
    end
end

% --- 4. Scalar Precomputations ---
LRp = L + R * (dt / 2);
LRn = L - R * (dt / 2);
load_mat = C * dz + dt / (2 * Rl);

% --- 5. FDTD Time-Marching Loop ---
for t = 1:n_t - 1 
    % Update currents (Branches 1 to n_sec)
    for k = 1:n_sec
        dV = voltage(k+1, t) - voltage(k, t);
        current(k, t+1) = (LRn * current(k, t) - (dt / dz) * dV) / LRp;
    end
    
    % Update interior voltages (Nodes 2 to n_sec)
    for k = 2:n_sec
        dI = current(k, t+1) - current(k-1, t+1);
        voltage(k, t+1) = voltage(k, t) - (dt / (C * dz)) * dI;
    end
    
    % Source boundary voltage (Node 1 - Instantaneous KVL)
    voltage(1, t+1) = Vs(t+1) - Rs * current(1, t+1);
    
    % Load boundary voltage (Node n_sec + 1)
    voltage(end, t+1) = voltage(end, t) + ...
        (dt * (current(end, t+1) - voltage(end, t) / Rl)) / load_mat;
end

% --- 6. Plotting Block ---
figure('Name', 'Single Interconnect Simulation', 'NumberTitle', 'off');
plot(time * 1e9, Vs, 'k:', 'LineWidth', 1.5, 'DisplayName', 'Source Signal (V_s)'); hold on;
plot(time * 1e9, voltage(1, :), 'g-', 'LineWidth', 1.5, 'DisplayName', 'Input Node V(1)');
plot(time * 1e9, voltage(end, :), 'b-', 'LineWidth', 1.5, 'DisplayName', sprintf('Output Node V(%d)', n_sec + 1));

xlabel('Time (ns)');
ylabel('Voltage (V)');
title(sprintf('Single Line Wave Propagation (%d-Section Asymmetric Ladder)', n_sec));
legend('Location', 'northeast');
grid on;

% =========================================================================
% CURRENT & IMPEDANCE ANALYSIS PLOTTING BLOCK
% =========================================================================

% --- 1. Compute Dynamic Input Impedance Zin(t) ---
I_input = current(1, :);
V_input = voltage(1, :);
Z_in = V_input ./ I_input;

% Mask out divide-by-zero artifacts when current is near zero
I_thresh = 1e-4; % 100 uA threshold
Z_in(abs(I_input) < I_thresh) = NaN;

% --- 2. Compute Spatial Profile Snapshot at Peak Signal Arrival ---
[~, t_snap_idx] = max(voltage(end, :)); % Time index when far-end reaches max voltage
t_snap_val = time(t_snap_idx) * 1e9;

z_nodes_v = (0:n_sec) * dz * 1e3;          % Voltage node locations (mm)
z_nodes_i = ((1:n_sec) - 0.5) * dz * 1e3;  % Current node half-step locations (mm)

V_snap = voltage(:, t_snap_idx);
I_snap = current(:, t_snap_idx);

% Average adjacent voltage nodes to align spatially with interleaved current nodes
V_at_I_nodes = 0.5 * (V_snap(1:end-1) + V_snap(2:end));
Z_spatial = V_at_I_nodes ./ I_snap;
Z_spatial(abs(I_snap) < I_thresh) = NaN;

% --- 3. Figure 1: Current & Dynamic Input Impedance over Time ---
figure('Name', 'Current and Input Impedance Dynamics', 'NumberTitle', 'off');

% Subplot A: Current Waveforms at Input, Mid, and Load
subplot(2,1,1);
mid_idx = ceil(n_sec / 2);
plot(time * 1e9, current(1, :) * 1e3, 'g-', 'LineWidth', 1.5, ...
    'DisplayName', 'Input Current I(1)'); hold on;
plot(time * 1e9, current(mid_idx, :) * 1e3, 'm--', 'LineWidth', 1.5, ...
    'DisplayName', sprintf('Mid-Line Current I(%d)', mid_idx));
plot(time * 1e9, current(end, :) * 1e3, 'b-', 'LineWidth', 1.5, ...
    'DisplayName', sprintf('Load Current I(%d)', n_sec));
xlabel('Time (ns)');
ylabel('Current (mA)');
title('Line Current Waveforms at Key Locations');
legend('Location', 'northeast');
grid on;

% Subplot B: Dynamic Input Impedance Zin(t)
subplot(2,1,2);
plot(time * 1e9, Z_in, 'r-', 'LineWidth', 1.5, 'DisplayName', 'Transient Z_{in}(t)'); hold on;
yline(real(Z_intrinsic), 'k--', 'LineWidth', 1.2, ...
    'DisplayName', sprintf('Z_0 Intrinsic (%.1f \\Omega)', real(Z_intrinsic)));
xlabel('Time (ns)');
ylabel('Impedance (\Omega)');
title('Dynamic Input Impedance Z_{in}(t) = V_{in}(t) / I_{in}(t)');
legend('Location', 'northeast');
grid on;

% --- 4. Figure 2: Spatial Voltage, Current, and Discrete Impedance Snapshot ---
figure('Name', 'Spatial Line Snapshot', 'NumberTitle', 'off');

% Subplot A: Spatial Voltage and Current Profiles
subplot(2,1,1);
yyaxis left
plot(z_nodes_v, V_snap, 'b-o', 'LineWidth', 1.5, 'MarkerSize', 4);
ylabel('Voltage (V)');
yyaxis right
plot(z_nodes_i, I_snap * 1e3, 'r-s', 'LineWidth', 1.5, 'MarkerSize', 4);
ylabel('Current (mA)');
xlabel('Line Position z (mm)');
title(sprintf('Spatial Profiles along Line at t = %.3f ns', t_snap_val));
grid on;

% Subplot B: Spatial Discrete Impedance Profile Z(z)
subplot(2,1,2);
stem(z_nodes_i, Z_spatial, 'm', 'LineWidth', 1.5, 'MarkerFaceColor', 'm'); hold on;
yline(real(Z_intrinsic), 'k--', 'LineWidth', 1.2, 'DisplayName', 'Z_0 Intrinsic');
xlabel('Line Position z (mm)');
ylabel('Local Impedance (\Omega)');
title(sprintf('Discrete Local Line Impedance Z(z_k) at t = %.3f ns', t_snap_val));
legend('Location', 'northeast');
grid on;