clc;
clear variables;
close all;

% ALL INTERCONNECTS ARE IDENTICAL 
% Number of coupled interconnects

n_cic = 4;

% Overall component values
R_total = 0; % Total Resistance of Interconnect
C_total = 1e-12; % Total Capacitance of Interconnect
L_total = 2.5e-9; % Total Impedance of Interconnect
l = 1e-3; % length of interconnects

% Component values per unit length
R = R_total/l; 
C = C_total/l;
L = L_total/l;
G = 0; % Conductance, I'm not using this for my model, but it is here if someone wants to

% Coupling and mutual values 
C_c = [C/11, C/29]; % Coupling with adjacent interconnect is first element, the one after that is second element, so on
ec = length(C_c); % Extent of Coupling 

% Parameter matrices
R_mat = zeros(n_cic); 
C_mat = zeros(n_cic);
G_mat = zeros(n_cic);

% Formulating the Resistance and Capacitance matrix 
for i = 1:n_cic
    for j = 1:n_cic
        if (j == i)
            R_mat(i,j) = R;
            C_mat(i,j) = C_mat(i,j) + C;
        elseif abs(j - i) <= ec
            C_mat(i,j) = -C_c(abs(j - i));
            C_mat(i,i) = C_mat(i,i) + C_c(abs(j - i));
        end
    end
end

% Running under the assumption that phase velocity is same for coupled interconnects as it is for isolated interconnect
vp = 1/sqrt(L*C);

% Inductance matrices
L_mat = inv(C_mat)/vp^2;
L0_mat = L*eye(n_cic);
M_mat = L_mat - L0_mat;

% It should be observed that the diagonal elements are not zero
disp("M_mat");
disp(M_mat);

f = 3e9; % Signal frequency
tflight = l/vp; % Rime of flight
disp("Time of Flight");
disp(tflight);
Z0 = sqrt((R + 2i*pi*f*L_total)/(2i*pi*f*C_total)); % Interconnect inherent impedance
disp("Z0");
disp(Z0);

% model setup
n_sec = 50; % number of sections
dz = l/n_sec; % length of each section 
dt = dz/vp; % simulating as one time step per section, you can go less time step but this is the minimum necessary
time = 0:dt:10/f; 
n_t = length(time);
voltage = zeros(n_cic, n_sec+1, n_t); 
current = zeros(n_cic, n_sec, n_t);

% Source voltage definition (line 2 powered, 1/3 duty cycle approx)
Vs = zeros(n_cic, n_t);
tedge = 20*dt;
tcycle1 = 1/f; % f is sample frequency
tcycle4 = 1/f; 
fracduty1 = 0.5;
fracduty4 = 0.5;

delay1 = 20*dt;
idxdelay1 = round(delay1/dt);
delay4 = 270*dt;
idxdelay4 = round(delay4/dt);

for i = 1:n_t - idxdelay1
    t_val = time(i);
    if mod(t_val, tcycle1) <= tedge
        Vs(1,i+idxdelay1) = mod(t_val, tcycle1) / tedge;
    elseif mod(t_val, tcycle1) <= tcycle1*fracduty1
        Vs(1,i+idxdelay1) = 1.0;
    elseif mod(t_val, tcycle1) <= tcycle1*fracduty1 + tedge
        Vs(1,i+idxdelay1) = (tcycle1*fracduty1 + tedge - mod(t_val, tcycle1))/tedge;
    end
end
Vs(3,:) = Vs(1,:);

for i = 1:n_t - idxdelay4
    t_val = time(i);
    if mod(t_val, tcycle4) <= tedge
        Vs(4,i+idxdelay4) = mod(t_val, tcycle4) / tedge;
    elseif mod(t_val, tcycle4) <= tcycle4*fracduty4
        Vs(4,i+idxdelay4) = 1.0;
    elseif mod(t_val, tcycle4) <= tcycle4*fracduty4 + tedge
        Vs(4,i+idxdelay4) = (tcycle4*fracduty4 + tedge - mod(t_val, tcycle4))/tedge;
    end
end
Vs(2,:) = 1 - Vs(4,:);

s = 2*pi*1i*f;
Zsys_mat = sqrtm((R_mat/s + L_mat)*C_mat)/C_mat;
disp("Zsys_mat");
disp(Zsys_mat);

% Realistic 4x4 CMOS Driver Output Impedance Matrix Zsrc(s)
% Assumes 4 independent X2/X4 buffer stages (~28nm-45nm node)
% Port order: [1: A_top, 2: B_bar, 3: A_bot, 4: B]

% Effective driver ON-resistances (Ohms)
% Note: PMOS pull-up (~130 Ohm) vs NMOS pull-down (~110 Ohm) slightly differs by state
R_on = [120, 125, 120, 115]; 

% Driver output drain + pin parasitic capacitances (Farads)
C_drv = [1.8e-15, 1.9e-15, 1.8e-15, 1.7e-15];

% Diagonal Admittance and Impedance matrices at frequency s = j*w
Ys_mat_generator = @(s) diag(1 ./ R_on + s .* C_drv);
Ys_mat = Ys_mat_generator(s);
Zs_mat = inv(Ys_mat);

% Realistic 4x4 MOS Load Matrix for Left Side of Static CMOS XOR Gate
% Port order: [1: A (top PMOS), 2: B_bar (bot PMOS), 3: A (top NMOS), 4: B (bot NMOS)]
% Typical values for a medium-drive ~28nm-45nm standard cell

% Gate resistances (Ohms) - PMOS wider -> lower Rg; NMOS narrower -> higher Rg
Rg = diag([35, 35, 55, 55]); 

% Effective terminal capacitance matrix (Farads)
% Diagonal = total self-capacitance seen at each gate pin
% Off-diagonal = negative of mutual capacitance between gate pins
C11 = 2.25e-15;  % Top PMOS (A)
C22 = 2.35e-15;  % Bottom PMOS (B_bar) - sees both Np and OUT
C33 = 1.35e-15;  % Top NMOS (A) - sees both Nn and OUT
C44 = 1.25e-15;  % Bottom NMOS (B)

C12 = 0.50e-15;  % Coupling via shared PMOS node Np + adjacent pin layout
C23 = 0.20e-15;  % Coupling via shared OUT node + adjacent pin layout
C34 = 0.30e-15;  % Coupling via shared NMOS node Nn + adjacent pin layout
C13 = 0.02e-15;  % Weak non-adjacent layout parasitic
C24 = 0.02e-15;  % Weak non-adjacent layout parasitic
C14 = 0.005e-15; % Far-end layout parasitic

C_mos = [ C11, -C12, -C13, -C14;
         -C12,  C22, -C23, -C24;
         -C13, -C23,  C33, -C34;
         -C14, -C24, -C34,  C44];

% Frequency-dependent Zload(s) calculation (for a given complex frequency s = j*w)
% Admittance of capacitive network in series with gate resistance matrix Rg:
% Y_cap(s) = s * C_mos  -->  Z_load(s) = Rg + inv(s * C_mos)

Zl_mat_finder = @(s) Rg + inv(s * C_mos);

% our Zl_mat
Zl_mat = Zl_mat_finder(s);
Zl_inv_mat = inv(Zl_mat);

% % Ladder update matrices
% LRp = L_mat + R_mat*dt/2;
% LRn = L_mat - R_mat*dt/2;
% CGp = C_mat + G_mat*dt/2;
% CGn = C_mat - G_mat*dt/2;
% 
% load_mat = C_mat*dz + Zl_inv_mat*dt/2;
% 
% % Solving loop for ladder model
% for t = 1:n_t-1 
%     % Update currents
%     for k = 1:n_sec
%         current(:,k,t+1) = LRp\(LRn*current(:,k,t) - dt*(voltage(:,k+1,t) - voltage(:,k,t))/dz);
%     end
%     % Update voltages
%     for k = 2:n_sec
%         voltage(:,k,t+1) = CGp\(CGn*voltage(:,k,t) - dt*(current(:,k,t+1) - current(:,k-1,t+1))/dz);
%     end
%     % Source boundary condition
%     voltage(:,1,t+1) = Vs(:,t+1) - Zs_mat*current(:,1,t+1);
%     % Load boundary condition
%     voltage(:,end,t+1) = voltage(:,end,t) + load_mat\(dt*(current(:,end,t+1) - Zl_inv_mat*voltage(:,end,t)));
% end
% 
% %% Interactive Interconnect Node Voltage Explorer
% num_nodes = n_sec + 1;
% x_mm = (0:n_sec) * dz * 1e3;       % Spatial coordinate along line (mm)
% t_ns = time * 1e9;                 % Time vector (ns)
% peak_v = max(abs(voltage), [], 3); % Peak |V| at every (line, node)
% 
% fig = figure('Name', 'Interconnect Node Voltage Explorer', ...
%              'NumberTitle', 'off', 'Color', 'w', 'Position', [150 150 950 620]);
% 
% % --- Top Panel: Clickable Interconnect Bars & Nodes ---
% ax_map = subplot(2, 1, 1);
% hold(ax_map, 'on');
% colormap(ax_map, 'turbo');
% 
% for i = 1:n_cic
%     % Draw interconnect bar
%     plot(ax_map, [x_mm(1), x_mm(end)], [i, i], '-', ...
%          'Color', [0.75 0.75 0.75], 'LineWidth', 3, 'PickableParts', 'none');
%     % Draw n_sec + 1 clickable nodes colored by peak voltage
%     scatter(ax_map, x_mm, repmat(i, 1, num_nodes), 45, peak_v(i, :), ...
%             'filled', 'PickableParts', 'none');
% end
% 
% % Highlight marker for currently selected node(s)
% h_sel = plot(ax_map, x_mm(1), 2, 'ko', 'MarkerSize', 11, ...
%              'LineWidth', 2, 'PickableParts', 'none');
% 
% cb = colorbar(ax_map);
% cb.Label.String = 'Peak |Voltage| (V)';
% yticks(ax_map, 1:n_cic);
% yticklabels(ax_map, arrayfun(@(x) sprintf('Line %d', x), 1:n_cic, 'UniformOutput', false));
% ylim(ax_map, [0.4, n_cic + 0.6]);
% xlim(ax_map, [x_mm(1) - 0.02, x_mm(end) + 0.02]);
% xlabel(ax_map, 'Position along interconnect (mm)');
% title(ax_map, 'Click any node to inspect V(t) | Shift/Right-click to compare | Arrow keys to step');
% grid(ax_map, 'on');
% 
% % --- Bottom Panel: Voltage vs. Time Waveform ---
% ax_plot = subplot(2, 1, 2);
% grid(ax_plot, 'on');
% 
% % Clear button for overlaid comparisons
% uicontrol(fig, 'Style', 'pushbutton', 'String', 'Reset Selection', ...
%           'Units', 'normalized', 'Position', [0.83 0.94 0.13 0.04], ...
%           'Callback', @(~, ~) onClear(fig));
% 
% % Store state on the figure and attach callbacks
% data.voltage   = voltage;
% data.t_ns      = t_ns;
% data.x_mm      = x_mm;
% data.n_cic     = n_cic;
% data.num_nodes = num_nodes;
% data.selected  = [2, 1]; % Default: Line 2, Node 1 (driven input)
% data.ax_map    = ax_map;
% data.ax_plot   = ax_plot;
% data.highlight = h_sel;
% fig.UserData   = data;
% 
% ax_map.ButtonDownFcn    = @(~, evt) onMapClick(fig, evt);
% fig.WindowKeyPressFcn   = @(~, evt) onKeyPress(fig, evt);
% 
% updateView(fig);
% 
% %% Helper Functions
% function onMapClick(fig, evt)
%     data = fig.UserData;
%     pt = evt.IntersectionPoint;
%     line_idx = min(max(round(pt(2)), 1), data.n_cic);
%     [~, node_idx] = min(abs(data.x_mm - pt(1)));
% 
%     if strcmp(fig.SelectionType, 'normal')
%         data.selected = [line_idx, node_idx];
%     else
%         % Shift-click or right-click toggles/adds traces for comparison
%         exists = ismember(data.selected, [line_idx, node_idx], 'rows');
%         if any(exists) && size(data.selected, 1) > 1
%             data.selected(exists, :) = [];
%         elseif ~any(exists)
%             data.selected = [data.selected; line_idx, node_idx];
%         end
%     end
% 
%     fig.UserData = data;
%     updateView(fig);
% end
% 
% function onKeyPress(fig, evt)
%     data = fig.UserData;
%     curr = data.selected(end, :);
%     switch evt.Key
%         case 'rightarrow'
%             curr(2) = min(curr(2) + 1, data.num_nodes);
%         case 'leftarrow'
%             curr(2) = max(curr(2) - 1, 1);
%         case 'uparrow'
%             curr(1) = min(curr(1) + 1, data.n_cic);
%         case 'downarrow'
%             curr(1) = max(curr(1) - 1, 1);
%         otherwise
%             return;
%     end
%     data.selected = curr;
%     fig.UserData = data;
%     updateView(fig);
% end
% 
% function onClear(fig)
%     data = fig.UserData;
%     data.selected = data.selected(1, :);
%     fig.UserData = data;
%     updateView(fig);
% end
% 
% function updateView(fig)
%     data = fig.UserData;
%     sel = data.selected;
% 
%     % Update highlight rings on the bar diagram
%     set(data.highlight, 'XData', data.x_mm(sel(:, 2)), 'YData', sel(:, 1));
% 
%     % Redraw voltage waveforms
%     cla(data.ax_plot);
%     hold(data.ax_plot, 'on');
%     for r = 1:size(sel, 1)
%         L = sel(r, 1);
%         N = sel(r, 2);
%         v_trace = squeeze(data.voltage(L, N, :));
%         plot(data.ax_plot, data.t_ns, v_trace, 'LineWidth', 1.5, ...
%              'DisplayName', sprintf('Line %d, Node %d (x = %.3f mm)', L, N, data.x_mm(N)));
%     end
%     hold(data.ax_plot, 'off');
%     grid(data.ax_plot, 'on');
%     xlabel(data.ax_plot, 'Time (ns)');
%     ylabel(data.ax_plot, 'Voltage (V)');
%     title(data.ax_plot, 'Node Voltage Over Time');
%     legend(data.ax_plot, 'show', 'Location', 'best');
% end
