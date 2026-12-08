clc;
clear variables;
close all;

%% 1. Simulation Time Setup
dt   = 0.2e-12;          % 0.2 ps time step (well below picosecond switching edges)
t_end = 1.5e-9;          % 1.5 ns total simulation
time = 0:dt:t_end;
n_t  = length(time);

%% 2. Node Definitions (General Node-Based Representation)
% Node 1: GND (0 V)
% Node 2: VDD (1.0 V)
% Node 3: VIN (driven via source resistor Rs to show Miller kickback!)
% Node 4: VOUT (shared Pdrain - Ndrain node)
N_nodes = 4;
nGND = 1; nVDD = 2; nVIN = 3; nVOUT = 4;

V = zeros(N_nodes, n_t);
V(nGND, :)  = 0.0;
V(nVDD, :)  = 1.0;
V(nVIN, 1)  = 0.0;
V(nVOUT, 1) = 1.0;       % Initial steady-state: VIN=0 -> VOUT=1

%% 3. Input Pulse & Source Resistance
% Using a small series Rs (e.g. 50 Ohm) on VIN lets you observe the real Miller plateau!
Rs = 50;                 
Gs = 1 / Rs;
Cload = 2e-15;           % Optional 2 fF fan-out load capacitance on VOUT

Vsrc = zeros(1, n_t);
trise = 30e-12;          % 30 ps rise/fall edges
for k = 1:n_t
    t = time(k);
    if t < 200e-12
        Vsrc(k) = 0.0;
    elseif t < 200e-12 + trise
        Vsrc(k) = (t - 200e-12) / trise;
    elseif t < 750e-12
        Vsrc(k) = 1.0;
    elseif t < 750e-12 + trise
        Vsrc(k) = 1.0 - (t - 750e-12) / trise;
    else
        Vsrc(k) = 0.0;
    end
end

%% 4. Device Sizing (PMOS ~2.5x wider than NMOS for symmetric drive)
Wn = 500e-9;  Ln = 50e-9;
Wp = 1250e-9; Lp = 50e-9;

%% 5. Time-Stepping Nodal KCL Loop
for n = 1:n_t - 1
    V_prev = V(:, n);
    Y = zeros(N_nodes, N_nodes);
    J = zeros(N_nodes, 1);

    % --- Evaluate & Stamp NMOS: [nG, nD, nS, nB] = [nVIN, nVOUT, nGND, nGND] ---
    [Ids_n, gmf_n, gmr_n, gmbf_n, gmbr_n, gds_n, Cgs_n, Cgd_n, Cgb_n, Csb_n, Cdb_n] = ...
        params_NMOS(V_prev(nVIN), V_prev(nVOUT), V_prev(nGND), V_prev(nGND), Wn, Ln);
    params_n = [Ids_n, gmf_n, gmr_n, gmbf_n, gmbr_n, gds_n, Cgs_n, Cgd_n, Cgb_n, Csb_n, Cdb_n];
    [Y, J] = stamp_MOSFET(Y, J, [nVIN, nVOUT, nGND, nGND], params_n, V_prev, dt);

    % --- Evaluate & Stamp PMOS: [nG, nD, nS, nB] = [nVIN, nVOUT, nVDD, nVDD] ---
    [Ids_p, gmf_p, gmr_p, gmbf_p, gmbr_p, gds_p, Cgs_p, Cgd_p, Cgb_p, Csb_p, Cdb_p] = ...
        params_PMOS(V_prev(nVIN), V_prev(nVOUT), V_prev(nVDD), V_prev(nVDD), Wp, Lp);
    params_p = [Ids_p, gmf_p, gmr_p, gmbf_p, gmbr_p, gds_p, Cgs_p, Cgd_p, Cgb_p, Csb_p, Cdb_p];
    [Y, J] = stamp_MOSFET(Y, J, [nVIN, nVOUT, nVDD, nVDD], params_p, V_prev, dt);

    % --- Stamp Input Driver Resistance Rs between Vsrc(n+1) and nVIN ---
    Y(nVIN, nVIN) = Y(nVIN, nVIN) + Gs;
    J(nVIN)       = J(nVIN) + Gs * Vsrc(n+1);

    % --- Stamp Output Load Capacitance Cload between nVOUT and nGND ---
    G_cl = Cload / dt;
    Y(nVOUT, nVOUT) = Y(nVOUT, nVOUT) + G_cl;
    J(nVOUT)        = J(nVOUT) + G_cl * V_prev(nVOUT);

    % --- Enforce Ideal Supply Rails (Dirichlet boundary rows for GND & VDD) ---
    Y(nGND, :) = 0; Y(nGND, nGND) = 1; J(nGND) = 0.0;
    Y(nVDD, :) = 0; Y(nVDD, nVDD) = 1; J(nVDD) = 1.0;

    % --- Solve Simultaneous KCL for Next Time Step ---
    V(:, n+1) = Y \ J;
end

%% 6. Plot Waveforms
figure('Color', 'w', 'Name', 'CMOS Inverter Transient');
plot(time * 1e9, Vsrc, '--k', 'LineWidth', 1.2, 'DisplayName', 'V_{src} (Ideal Input)');
hold on;
plot(time * 1e9, V(nVIN, :), 'b', 'LineWidth', 1.6, 'DisplayName', 'V_{in} (Gate Pin - Miller Plateau)');
plot(time * 1e9, V(nVOUT, :), 'r', 'LineWidth', 1.8, 'DisplayName', 'V_{out} (Shared Drain)');
grid on;
xlabel('Time (ns)');
ylabel('Voltage (V)');
title('Large-Signal CMOS NOT Gate Transient (4-Terminal Stamp)');
legend('Location', 'best');