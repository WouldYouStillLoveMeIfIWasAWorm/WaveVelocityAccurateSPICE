%% run_branched_cmos_demo.m
% End-to-end transient demo using:
%   - params_NMOS.m & params_PMOS.m
%   - stamp_MOSFET.m
%   - step_interconnect_I.m & step_interconnect_V.m
%   - stamp_interconnect.m
%
% Circuit Topology:
%   [Vsrc] --(50 Ohm)--> [Inverter 1] --> [nDrvOut]
%                                            |
%                                      (Line 1: 1.5 mm)
%                                            |
%                                        [nSplit] (T-Junction)
%                                        /      \
%                         (Line 2: 0.5 mm)      (Line 3: 2.0 mm)
%                                      /          \
%                                 [nGateP]      [nGateN]
%                                     \            /
%                                      [Inverter 2] --> [nLoadOut]

clc; clearvars; close all;

%% 1. Global Nodes (8 nodes total)
nGND     = 1;
nVDD     = 2;
nIn1     = 3;   % Gate of Driver Inverter
nDrvOut  = 4;   % Output of Driver Inverter / Near end of Trunk (Line 1)
nSplit   = 5;   % T-Junction where Trunk splits into two gate branches
nGateP   = 6;   % Far end of Line 2 -> Receiver PMOS Gate
nGateN   = 7;   % Far end of Line 3 -> Receiver NMOS Gate
nLoadOut = 8;   % Output of Receiver Inverter
N_nodes  = 8;

%% 2. Interconnect Line Helper & Creation (Using your exact struct fields)
% Per-unit-length transmission line parameters (typical on-chip global metal)
R_pul = 25e3;       % 25 kOhm/m  (25 Ohm/mm)
L_pul = 400e-9;     % 400 nH/m
C_pul = 160e-12;    % 160 pF/m   (Z0 = sqrt(L/C) = 50 Ohm, vp = 1.25e8 m/s)
G_pul = 0;          % 0 S/m

vp = 1 / sqrt(L_pul * C_pul);
dz_target = 50e-6;  % 50 um spatial grid

% CFL time-step limit: dt < dz / vp  (50 um / 1.25e8 m/s = 0.4 ps -> use 0.1 ps)
dt    = 0.1e-12;
t_end = 2e-9;
time  = dt:dt:t_end;
n_t   = length(time);

% Build the 3 interconnect structs
lines(1) = make_line(nDrvOut, nSplit, 5.0e-3, dz_target, dt, R_pul, L_pul, C_pul, G_pul);
lines(2) = make_line(nSplit,  nGateP, 0.5e-3, dz_target, dt, R_pul, L_pul, C_pul, G_pul);
lines(3) = make_line(nSplit,  nGateN, 5.0e-3, dz_target, dt, R_pul, L_pul, C_pul, G_pul);
num_lines = length(lines);

%% 3. MOSFET Netlist Definition (4 Transistors total)
% Each entry: struct('type', 'N'/'P', 'nodes', [nG, nD, nS, nB], 'W', ..., 'L', ...)
mosfets = [
    % Driver Inverter (sized larger to drive the 50-Ohm line)
    struct('type', 'N', 'nodes', [nIn1,   nDrvOut,  nGND, nGND], 'W', 2.0e-6, 'L', 50e-9)
    struct('type', 'P', 'nodes', [nIn1,   nDrvOut,  nVDD, nVDD], 'W', 5.0e-6, 'L', 50e-9)
    % Receiver Inverter (split gates: PMOS gets Line 2, NMOS gets Line 3)
    struct('type', 'N', 'nodes', [nGateN, nLoadOut, nGND, nGND], 'W', 1.0e-6, 'L', 50e-9)
    struct('type', 'P', 'nodes', [nGateP, nLoadOut, nVDD, nVDD], 'W', 2.5e-6,'L', 50e-9)
];
num_mosfets = length(mosfets);

%% 4. Input Pulse & Initial Steady State (t = 0)
% Start at Vsrc = 1.0 V -> nDrvOut = 0 V -> nLoadOut = 1.0 V, then fall to 0 V at t = 150 ps
Vsrc = ones(1, n_t);
t_start = 500e-12;
t_trans  = 50e-12;
for k = 1:n_t
    t = time(k);
    if t < t_start
        Vsrc(k) = 1.0;
    elseif t < t_start + t_trans
        Vsrc(k) = 1.0 - (t - t_start) / t_trans;
    else
        Vsrc(k) = 0.0;
    end
end

Vsrc = Vsrc + fliplr(Vsrc);

V = zeros(N_nodes, n_t);
V(nGND, 1)     = 0.0;
V(nVDD, 1)     = 1.0;
V(nIn1, 1)     = 1.0;
V(nDrvOut, 1)  = 0.0;
V(nSplit, 1)   = 0.0;
V(nGateP, 1)   = 0.0;
V(nGateN, 1)   = 0.0;
V(nLoadOut, 1) = 1.0;

Rs    = 50;       % Input source resistance (Ohm)
Cload = 2e-15;    % Final output load cap on nLoadOut (2 fF)

%% 5. Main Time-Stepping Solver Loop
for n = 1:n_t - 1
    V_prev = V(:, n);

    % --- STEP A: Advance interior FDTD wave states for all lines ---
    for m = 1:num_lines
        lines(m).I_next = step_interconnect_I( ...
            lines(m).V_curr, lines(m).I_curr, lines(m).LRp, lines(m).LRn, dt, lines(m).dz);
        lines(m).V_int_next = step_interconnect_V( ...
            lines(m).V_curr(:, 2:end-1), lines(m).I_next, lines(m).CGp, lines(m).CGn, dt, lines(m).dz);
    end

    % --- STEP B: Reset global MNA system (MNA sees ONLY stamps) ---
    Y = zeros(N_nodes, N_nodes);
    J = zeros(N_nodes, 1);

    % --- STEP C: Stamp all MOSFETs ---
    for k = 1:num_mosfets
        nd = mosfets(k).nodes;
        if mosfets(k).type == 'N'
            [Ids, gmf, gmr, gmbf, gmbr, gds, Cgs, Cgd, Cgb, Csb, Cdb] = ...
                params_NMOS(V_prev(nd(1)), V_prev(nd(2)), V_prev(nd(3)), V_prev(nd(4)), mosfets(k).W, mosfets(k).L);
        else
            [Ids, gmf, gmr, gmbf, gmbr, gds, Cgs, Cgd, Cgb, Csb, Cdb] = ...
                params_PMOS(V_prev(nd(1)), V_prev(nd(2)), V_prev(nd(3)), V_prev(nd(4)), mosfets(k).W, mosfets(k).L);
        end
        p_vec = [Ids, gmf, gmr, gmbf, gmbr, gds, Cgs, Cgd, Cgb, Csb, Cdb];
        [Y, J] = stamp_MOSFET(Y, J, nd, p_vec, V_prev, dt);
    end

    % --- STEP D: Stamp all FDTD interconnects (boundaries only) ---
    for m = 1:num_lines
        [Y, J] = stamp_interconnect(Y, J, lines(m), V_prev, dt);
    end

    % --- STEP E: Stamp passive terminations & ideal supply rails ---
    % Input driver resistor Rs between Vsrc(n+1) and nIn1
    Gs = 1 / Rs;
    Y(nIn1, nIn1) = Y(nIn1, nIn1) + Gs;
    J(nIn1)       = J(nIn1) + Gs * Vsrc(n+1);

    % Load capacitance Cload on nLoadOut
    G_cl = Cload / dt;
    Y(nLoadOut, nLoadOut) = Y(nLoadOut, nLoadOut) + G_cl;
    J(nLoadOut)           = J(nLoadOut) + G_cl * V_prev(nLoadOut);

    % Ideal supply rails (Dirichlet boundary rows)
    Y(nGND, :) = 0; Y(nGND, nGND) = 1; J(nGND) = 0.0;
    Y(nVDD, :) = 0; Y(nVDD, nVDD) = 1; J(nVDD) = 1.0;

    % --- STEP F: Solve simultaneous KCL across all nodes ---
    V(:, n+1) = Y \ J;

    % --- STEP G: Commit boundary voltages back into each line ---
    for m = 1:num_lines
        lines(m).V_curr = [V(lines(m).nNear, n+1), lines(m).V_int_next, V(lines(m).nFar, n+1)];
        lines(m).I_curr = lines(m).I_next;
    end
end

%% 6. Plot Waveforms
figure('Color', 'w', 'Name', 'Branched Interconnect + CMOS Transient');

subplot(2, 1, 1);
plot(time * 1e12, V(nIn1, :),    '--k', 'LineWidth', 1.2, 'DisplayName', 'V_{in1} (Driver Gate)'); hold on;
plot(time * 1e12, V(nDrvOut, :), 'b',   'LineWidth', 1.6, 'DisplayName', 'V_{drv\_out} (Line 1 Near)');
plot(time * 1e12, V(nSplit, :),  'm',   'LineWidth', 1.6, 'DisplayName', 'V_{split} (T-Junction)');
grid on; ylabel('Voltage (V)');
title('Driver Output & T-Junction Reflection');
legend('Location', 'best');

subplot(2, 1, 2);
plot(time * 1e12, V(nGateP, :),   'g', 'LineWidth', 1.6, 'DisplayName', 'V_{gateP} (Short 0.5 mm Branch)'); hold on;
plot(time * 1e12, V(nGateN, :),   'c', 'LineWidth', 1.6, 'DisplayName', 'V_{gateN} (Long 2.0 mm Branch)');
plot(time * 1e12, V(nLoadOut, :), 'r', 'LineWidth', 1.8, 'DisplayName', 'V_{load\_out} (Receiver Output)');
grid on; xlabel('Time (ps)'); ylabel('Voltage (V)');
title('Branch Arrival Skew & Receiver CMOS Switching');
legend('Location', 'best');

%% Local Helper to Initialize an Interconnect Struct
function line = make_line(nNear, nFar, len, dz_target, dt, R, L, C, G)
    n_sec = max(3, ceil(len / dz_target));
    dz    = len / n_sec;

    line.nNear  = nNear;
    line.nFar   = nFar;
    line.n_sec  = n_sec;
    line.dz     = dz;
    line.C      = C;

    % Precomputed leapfrog matrices
    line.LRp    = L + R * dt / 2;
    line.LRn    = L - R * dt / 2;
    line.CGp    = C + G * dt / 2;
    line.CGn    = C - G * dt / 2;

    % Initial zero states
    line.V_curr = zeros(1, n_sec + 1);
    line.I_curr = zeros(1, n_sec);
end