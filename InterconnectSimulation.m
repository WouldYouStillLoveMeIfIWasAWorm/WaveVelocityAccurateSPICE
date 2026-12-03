clc;
clear variables;
close all;

% SINGLE INTERCONNECT MODEL
% Overall component values
R_total = 0; % Total Resistance of Interconnect
C_total = 1e-12; % Total Capacitance of Interconnect
L_total = 2.5e-9; % Total Inductance of Interconnect
l = 1e-3; % length of interconnect

% Component values per unit length
R = R_total/l; 
C = C_total/l;
L = L_total/l;
G = 0; % Conductance, I'm not using this for my model, but it is here if someone wants to

% Phase velocity
vp = 1/sqrt(L*C);

f = 1e9; % Signal frequency
tflight = l/vp; % Time of flight
disp("Time of Flight");
disp(tflight);
Z0 = sqrt((R + 2i*pi*f*L_total)/(2i*pi*f*C_total)); % Interconnect inherent impedance
disp("Z0");
disp(Z0);

% model setup
n_sec = 20; % number of sections
dz = l/n_sec; % length of each section 
dt = dz/(5*vp); 
time = 0:dt:3/f; 
n_t = length(time);
voltage = zeros(n_sec+1, n_t); 
current = zeros(n_sec, n_t);

% Source voltage definition
Vs = zeros(1, n_t);
tedge = 20*dt;
tcycle = 1/f; % f is sample frequency
fracduty = 0.5;

delay = 50e-12;
idxdelay = round(delay/dt);

for i = 1:n_t - idxdelay
    t_val = time(i);
    if mod(t_val, tcycle) <= tedge
        Vs(i+idxdelay) = mod(t_val, tcycle) / tedge;
    elseif mod(t_val, tcycle) <= tcycle*fracduty
        Vs(i+idxdelay) = 1.0;
    elseif mod(t_val, tcycle) <= tcycle*fracduty + tedge
        Vs(i+idxdelay) = (tcycle*fracduty + tedge - mod(t_val, tcycle))/tedge;
    end
end

Vs = 5*Vs;

% Source and load parameters (scalar for single interconnect)
Rs = 0;
Rl = real(Z0); % Matched resistive load (use real part so time-domain stays real)

% Ladder update coefficients
LRp = L + R*dt/2;
LRn = L - R*dt/2;
CGp = C + G*dt/2;
CGn = C - G*dt/2;

load_coeff = C*dz + (1/Rl)*dt/2;

% Solving loop for ladder model
for t = 1:n_t-1 
    % Update currents
    for k = 1:n_sec
        current(k,t+1) = (LRn*current(k,t) - dt*(voltage(k+1,t) - voltage(k,t))/dz) / LRp;
    end
    % Update voltages
    for k = 2:n_sec
        voltage(k,t+1) = (CGn*voltage(k,t) - dt*(current(k,t+1) - current(k-1,t+1))/dz) / CGp;
    end
    % Source boundary condition
    voltage(1,t+1) = Vs(t+1) - Rs*current(1,t+1);
    % Load boundary condition
    voltage(end,t+1) = voltage(end,t) + (dt*(current(end,t+1) - voltage(end,t)/Rl)) / load_coeff;
end

%% Interactive Interconnect Node Voltage Explorer
num_nodes = n_sec + 1;
x_mm = (0:n_sec) * dz * 1e3;       % Spatial coordinate along line (mm)
t_ns = time * 1e9;                 % Time vector (ns)
peak_v = max(abs(voltage), [], 2)'; % Peak |V| at every node (1 x num_nodes)

fig = figure('Name', 'Interconnect Node Voltage Explorer', ...
             'NumberTitle', 'off', 'Color', 'w', 'Position', [150 150 950 620]);

% --- Top Panel: Clickable Interconnect Bar & Nodes ---
ax_map = subplot(2, 1, 1);
hold(ax_map, 'on');
colormap(ax_map, 'turbo');

% Draw interconnect bar
plot(ax_map, [x_mm(1), x_mm(end)], [1, 1], '-', ...
     'Color', [0.75 0.75 0.75], 'LineWidth', 3, 'PickableParts', 'none');

% Draw n_sec + 1 clickable nodes colored by peak voltage
scatter(ax_map, x_mm, ones(1, num_nodes), 55, peak_v, ...
        'filled', 'PickableParts', 'none');

% Highlight marker for currently selected node(s)
h_sel = plot(ax_map, x_mm(1), 1, 'ko', 'MarkerSize', 11, ...
             'LineWidth', 2, 'PickableParts', 'none');

cb = colorbar(ax_map);
cb.Label.String = 'Peak |Voltage| (V)';
% Prevent warning if peak_v is uniform across all nodes
if min(peak_v) == max(peak_v)
    clim(ax_map, [min(peak_v) - 0.1, max(peak_v) + 0.1]);
end
yticks(ax_map, 1);
yticklabels(ax_map, {'Line 1'});
ylim(ax_map, [0.5, 1.5]);
xlim(ax_map, [x_mm(1) - 0.02, x_mm(end) + 0.02]);
xlabel(ax_map, 'Position along interconnect (mm)');
title(ax_map, 'Click any node to inspect V(t) | Shift/Right-click to compare | Left/Right arrows to step');
grid(ax_map, 'on');

% --- Bottom Panel: Voltage vs. Time Waveform ---
ax_plot = subplot(2, 1, 2);
grid(ax_plot, 'on');

% Clear button for overlaid comparisons
uicontrol(fig, 'Style', 'pushbutton', 'String', 'Reset Selection', ...
          'Units', 'normalized', 'Position', [0.83 0.94 0.13 0.04], ...
          'Callback', @(~, ~) onClear(fig));

% Store state on the figure and attach callbacks
data.voltage   = voltage;
data.t_ns      = t_ns;
data.x_mm      = x_mm;
data.num_nodes = num_nodes;
data.selected  = 1; % Default: Node 1 (driven input)
data.ax_map    = ax_map;
data.ax_plot   = ax_plot;
data.highlight = h_sel;
fig.UserData   = data;

ax_map.ButtonDownFcn    = @(~, evt) onMapClick(fig, evt);
fig.WindowKeyPressFcn   = @(~, evt) onKeyPress(fig, evt);

updateView(fig);

%% Helper Functions
function onMapClick(fig, evt)
    data = fig.UserData;
    pt = evt.IntersectionPoint;
    [~, node_idx] = min(abs(data.x_mm - pt(1)));

    if strcmp(fig.SelectionType, 'normal')
        data.selected = node_idx;
    else
        % Shift-click or right-click toggles/adds traces for comparison
        exists = (data.selected == node_idx);
        if any(exists) && numel(data.selected) > 1
            data.selected(exists) = [];
        elseif ~any(exists)
            data.selected = [data.selected, node_idx];
        end
    end

    fig.UserData = data;
    updateView(fig);
end

function onKeyPress(fig, evt)
    data = fig.UserData;
    curr = data.selected(end);
    switch evt.Key
        case 'rightarrow'
            curr = min(curr + 1, data.num_nodes);
        case 'leftarrow'
            curr = max(curr - 1, 1);
        otherwise
            return;
    end
    data.selected = curr;
    fig.UserData = data;
    updateView(fig);
end

function onClear(fig)
    data = fig.UserData;
    data.selected = data.selected(1);
    fig.UserData = data;
    updateView(fig);
end

function updateView(fig)
    data = fig.UserData;
    sel = data.selected;

    % Update highlight rings on the bar diagram
    set(data.highlight, 'XData', data.x_mm(sel), 'YData', ones(size(sel)));

    % Redraw voltage waveforms
    cla(data.ax_plot);
    hold(data.ax_plot, 'on');
    for r = 1:numel(sel)
        N = sel(r);
        v_trace = data.voltage(N, :);
        plot(data.ax_plot, data.t_ns, v_trace, 'LineWidth', 1.5, ...
             'DisplayName', sprintf('Node %d (x = %.3f mm)', N, data.x_mm(N)));
    end
    hold(data.ax_plot, 'off');
    grid(data.ax_plot, 'on');
    xlabel(data.ax_plot, 'Time (ns)');
    ylabel(data.ax_plot, 'Voltage (V)');
    title(data.ax_plot, 'Node Voltage Over Time');
    legend(data.ax_plot, 'show', 'Location', 'best');
end