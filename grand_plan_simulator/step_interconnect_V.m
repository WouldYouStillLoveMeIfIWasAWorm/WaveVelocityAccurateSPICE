function V_int_next = step_interconnect_V(V_int_curr, I_next, CGp, CGn, dt, dz)
% STEP_INTERCONNECT_V Advances interior node voltages (k = 2 to n_sec) from t to t+1.
% Boundary nodes (k = 1 and k = end) are solved by the outer nodal KCL solver.

    dI = I_next(:, 2:end) - I_next(:, 1:end-1);
    V_int_next = CGp \ (CGn * V_int_curr - (dt / dz) * dI);
end