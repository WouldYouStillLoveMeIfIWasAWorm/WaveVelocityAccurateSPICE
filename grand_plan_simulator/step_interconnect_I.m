function I_next = step_interconnect_I(V_curr, I_curr, LRp, LRn, dt, dz)
% STEP_INTERCONNECT_I Advances section currents from t to t+1/2.
% Works identically for n_cic = 1 (scalars) or n_cic > 1 (matrices).

    dV = V_curr(:, 2:end) - V_curr(:, 1:end-1);
    I_next = LRp \ (LRn * I_curr - (dt / dz) * dV);
end