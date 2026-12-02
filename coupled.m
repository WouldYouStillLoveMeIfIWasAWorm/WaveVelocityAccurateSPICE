clc;
clear variables;
close all;

% number of coupled interconnects
n_cic = 5;

% overall component values
R_total = 0;
C_total = 1e-12;
L_total = 2.5e-9;
l = 1e-3;

% component values per unit length
R = R_total/l;
L = L_total/l;
C = C_total/l;
G = 0;

% coupling and mutual values (considering only adjacent coupling)
% ec is extent of coupling
% since it is 1 for now, we aren't defining multiple C_c or L_m
C_c = C/10;
L_m = L/10;
ec = 1;

% the matrices
R_mat = zeros(n_cic);
L_mat = zeros(n_cic);
C_mat = zeros(n_cic);
G_mat = zeros(n_cic);

for i = 1:n_cic
    for j = 1:n_cic
        if (j == i)

            R_mat(i,j) = R;
            num_coupled_neighbors = min(ec, i-1) + min(ec, n_cic-i);
            C_mat(i,j) = C + num_coupled_neighbors*C_c;
            L_mat(i,j) = L;

        elseif (abs(i-j) == ec)

            R_mat(i,j) = 0;
            C_mat(i,j) = -C_c;
            L_mat(i,j) = L_m;

        end
    end
end

% phase velocity and signal frequency 
vp = sqrtm(min(eig(L_mat*C_mat)))^-1;
f = 1e9;
tflight = l/vp;

Z_intrinsic = sqrtm((R + 2i*pi*f*L)/(2i*pi*f*C));
disp(Z_intrinsic);

% ladder model setup
n_sec_ladder = 20;
dz_ladder = l/n_sec_ladder;
dt_ladder = dz_ladder/vp;
time_ladder = 0:dt_ladder:1/f;
n_t_ladder = length(time_ladder);
voltage_ladder = zeros(n_cic, n_sec_ladder+1, n_t_ladder); 
current_ladder = zeros(n_cic, n_sec_ladder, n_t_ladder);

% pi model setup
n_sec_pi = 5;
dz_pi = l/n_sec_pi;
dt_pi = dz_pi/vp;
time_pi = 0:dt_pi:1/f;
n_t_pi = length(time_pi);
voltage_pi = zeros(n_cic, n_sec_pi+1, n_t_pi);
current_pi = zeros(n_cic, n_sec_pi, n_t_pi);

% for now, most ideal case possible, source impedance is zero 
% voltage vector first input is directly source 
% defining source for first line only, other two remain unpowered.
% approx 1/3 duty cycle

Vs_ladder = zeros(n_cic, n_t_ladder);
Vs_pi = zeros(n_cic, n_t_pi);
tedge = dt_ladder;
tcycle = 1/f;
fracduty = tflight/tcycle;

for i = 1:1/(dt_ladder*f)

    t_val = time_ladder(i);
    if mod(t_val, tcycle) <= tedge
        Vs_ladder(2,i) = mod(t_val, tcycle) / tedge;
    elseif mod(t_val, tcycle) <= tcycle*fracduty
        Vs_ladder(2,i) = 1.0;
    elseif mod(t_val, tcycle) <= tcycle*fracduty + tedge
        Vs_ladder(2,i) = (tcycle*fracduty + tedge - mod(t_val, tcycle))/tedge;
    end

end

for i = 1:1/(dt_pi*f)

    t_val = time_pi(i);
    if mod(t_val, tcycle) <= tedge
        Vs_pi(2,i) = mod(t_val, tcycle) / tedge;
    elseif mod(t_val, tcycle) <= tcycle*fracduty
        Vs_pi(2,i) = 1.0;
    elseif mod(t_val, tcycle) <= tcycle*fracduty + tedge
        Vs_pi(2,i) = (tcycle*fracduty + tedge - mod(t_val, tcycle))/tedge;
    end

end

% some common matrices
Rs = 0;
Rl = inf;
Rs_mat = eye(n_cic)*Rs;
Rl_mat = eye(n_cic)*Rl;
Rs_inv_mat = eye(n_cic)/Rs;
Rl_inv_mat = eye(n_cic)/Rl;

% boundary conditions are not common
% doing ladder boundary condition matrices now
LRp_ladder = L_mat + R_mat*dt_ladder/2;
LRn_ladder = L_mat - R_mat*dt_ladder/2;
CGp_ladder = C_mat + G_mat*dt_ladder/2;
CGn_ladder = C_mat - G_mat*dt_ladder/2;
% ladder with only the RLC element has no source matrix
ladder_load_mat = C_mat*dz_ladder + Rl_inv_mat*dt_ladder/2;

% actual solving loop for ladder
for t = 1:n_t_ladder-1 

    % update currents
    for k = 1:n_sec_ladder
        current_ladder(:,k,t+1) = LRp_ladder\(LRn_ladder*current_ladder(:,k,t) - dt_ladder*(voltage_ladder(:,k+1,t) - voltage_ladder(:,k,t))/dz_ladder);
    end

    % update voltages
    for k = 2:n_sec_ladder
        voltage_ladder(:,k,t+1) = CGp_ladder\(CGn_ladder*voltage_ladder(:,k,t) - dt_ladder*(current_ladder(:,k,t+1) - current_ladder(:,k-1,t+1))/dz_ladder);
    end

    % check source voltage
    voltage_ladder(:,1,t+1) = Vs_ladder(:,t+1) - Rs*current_ladder(:,1,t+1);

    % check load voltage
    voltage_ladder(:,end,t+1) = voltage_ladder(:,end,t) + ladder_load_mat\(dt_ladder*(current_ladder(:,end,t+1) - Rl_inv_mat*voltage_ladder(:,end,t)));

end

% doing pi matrices now 
LRp_pi = L_mat + R_mat*dt_pi/2;
LRn_pi = L_mat - R_mat*dt_pi/2;
CGp_pi = C_mat + G_mat*dt_pi/2;
CGn_pi = C_mat - G_mat*dt_pi/2;
% pi model has source matrix too, as half capacitance charging 
pi_source_mat = C_mat*dz_pi/2 + Rs_inv_mat*dt_pi/2;
pi_load_mat = C_mat*dz_pi/2 + Rl_inv_mat*dt_pi/2;

% actual solving loop for pi
for t = 1:n_t_pi-1 

    % update currents
    for k = 1:n_sec_pi
        current_pi(:,k,t+1) = LRp_pi\(LRn_pi*current_pi(:,k,t) - dt_pi*(voltage_pi(:,k+1,t) - voltage_pi(:,k,t))/dz_pi);
    end

    % update voltages
    for k = 2:n_sec_pi
        voltage_pi(:,k,t+1) = CGp_pi\(CGn_pi*voltage_pi(:,k,t) - dt_pi*(current_pi(:,k,t+1) - current_pi(:,k-1,t+1))/dz_pi);
    end

    % check source voltage
    voltage_pi(:,1,t+1) = voltage_pi(:,1,t) + pi_source_mat\(dt_pi*(Rs_inv_mat*((Vs_pi(:,t+1) + Vs_pi(:,t))/2 - voltage_pi(:,1,t)) - current_pi(:,1,t+1)));

    % check load voltage
    voltage_pi(:,end,t+1) = voltage_pi(:,end,t) + pi_load_mat\(dt_pi*(current_pi(:,end,t+1) - Rl_inv_mat*voltage_pi(:,end,t)));

end

% =========================================================================
% GENERALIST MULTI-LINE PLOTTING BLOCK
% =========================================================================

figure('Name', 'Interconnect Signal Analysis', 'NumberTitle', 'off');

for line_idx = 1:n_cic
    subplot(n_cic, 1, line_idx);
    hold on;
    
    % 1. Ideal Source Signal
    plot(time_ladder * 1e9, Vs_ladder(line_idx, :), 'k:', 'LineWidth', 1.5, ...
        'DisplayName', 'Source Signal (V_s)');
    
    % 2. Line Input Signals (Node 1)
    plot(time_ladder * 1e9, squeeze(voltage_ladder(line_idx, 1, :)), 'g-', 'LineWidth', 1.5, ...
        'DisplayName', sprintf('Input (Ladder, %d sec)', n_sec_ladder));
    plot(time_pi * 1e9, squeeze(voltage_pi(line_idx, 1, :)), 'g--', 'LineWidth', 1.2, ...
        'DisplayName', sprintf('Input (\\pi-Model, %d sec)', n_sec_pi));
    
    % 3. Line Output Signals (Node end)
    plot(time_ladder * 1e9, squeeze(voltage_ladder(line_idx, end, :)), 'b-', 'LineWidth', 1.5, ...
        'DisplayName', sprintf('Output (Ladder, %d sec)', n_sec_ladder));
    plot(time_pi * 1e9, squeeze(voltage_pi(line_idx, end, :)), 'r--', 'LineWidth', 1.2, ...
        'DisplayName', sprintf('Output (\\pi-Model, %d sec)', n_sec_pi));
    
    % Formatting
    xlabel('Time (ns)');
    ylabel('Voltage (V)');
    title(sprintf('Interconnect Line %d of %d', line_idx, n_cic));
    legend('Location', 'northeast');
    grid on;
end