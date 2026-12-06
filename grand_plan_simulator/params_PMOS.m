function [Ids, gmf, gmr, gmbf, gmbr, gds, Cgs, Cgd, Cgb, Csb, Cdb] = params_PMOS(Vg, Varg_d, Varg_s, Vb, W, L)
% SPICE-convention PMOS evaluator:
%   - Vth_0 is negative (-0.30 V), matching standard SPICE .model cards
%   - Ids is defined as current flowing INTO Varg_d (so Ids <= 0 in normal operation)
%   - All conductances (gmf, gmr, gmbf, gmbr, gds) and capacitances are non-negative

    if nargin < 5, W = 500e-9; end
    if nargin < 6, L = 50e-9;  end

    % Role swap: normal PMOS conduction has Varg_s >= Varg_d
    if Varg_s >= Varg_d
        cur_sign = 1;
        Vd = Varg_d;
        Vs = Varg_s;
    else
        cur_sign = -1;
        Vd = Varg_s;
        Vs = Varg_d;
    end

    mu_p   = 0.010;          % m^2/(V*s) hole mobility
    C_ox   = 0.016;          % F/m^2 oxide capacitance per area
    K      = mu_p * C_ox * W / L;
    Vth_0  = -0.30;          % SPICE convention: negative threshold for enhancement PMOS (V)
    gamma  = 0.20;           % Body-effect coefficient (V^0.5)
    phi    = 0.30;           % Surface Fermi potential phi_F (V)
    lambda = 0.10;           % Channel-length modulation (1/V)
    small_constant = 1e-12;

    % PMOS internal magnitudes (type = -1 flips terminal voltage signs)
    Vsg = Vs - Vg;
    Vsd = Vs - Vd;
    Vbs = Vb - Vs;

    sqrt_term = sqrt(max(2*phi + Vbs, 1e-6));
    Vth = abs(Vth_0) + gamma * (sqrt_term - sqrt(2*phi));
    eta = gamma / (2 * sqrt_term);
    Vod = Vsg - Vth;

    Cox_tot = C_ox * W * L;
    Cov_tot = 0.1e-9 * W;

    if Vod > 0
        if Vsd >= Vod
            % Saturation mode
            Isd = (K/2) * (1 + lambda*Vsd) * Vod^2;
            gmf = (2*Isd/Vod) * (1 + cur_sign) / 2;
            gmr = (2*Isd/Vod) * (1 - cur_sign) / 2;
            gds = abs(lambda * Isd / (1 + lambda*Vsd));

            Cgs = Cov_tot + (1 + cur_sign)*(2/3)*Cox_tot/2;
            Cgd = Cov_tot + (1 - cur_sign)*(2/3)*Cox_tot/2;
            Cgb = 0;
        else
            % Triode mode
            Isd = K * (Vod*Vsd - (Vsd^2)/2) * (1 + lambda*Vsd);
            gmf = K * Vsd * (1 + lambda*Vsd) * (1 + cur_sign) / 2;
            gmr = K * Vsd * (1 + lambda*Vsd) * (1 - cur_sign) / 2;
            gds = abs(K * ((Vod - Vsd)*(1 + lambda*Vsd) + lambda*(Vod*Vsd - (Vsd^2)/2)));

            Cgs = Cov_tot + 0.5*Cox_tot;
            Cgd = Cov_tot + 0.5*Cox_tot;
            Cgb = 0;
        end

        gmbf = gmf * eta;
        gmbr = gmr * eta;
    else
        % Cutoff mode
        Isd  = 0;
        gmf  = small_constant * (1 + cur_sign) / 2;
        gmr  = small_constant * (1 - cur_sign) / 2;
        gmbf = small_constant * (1 + cur_sign) / 2;
        gmbr = small_constant * (1 - cur_sign) / 2;
        gds  = small_constant;

        Cgs = Cov_tot;
        Cgd = Cov_tot;
        Cgb = Cox_tot;
    end

    % SPICE convention: Ids flows INTO Varg_d (negative when Varg_s > Varg_d)
    Ids = -Isd * cur_sign;

    % Junction depletion capacitances (standard SPICE output names Csb, Cdb)
    Cj0_tot = 0.45e-9 * W;
    psi0    = 0.85;
    mj      = 0.45;
    Csb = Cj0_tot / ((1 + max(Vb - Varg_s, -0.5) / psi0)^mj);
    Cdb = Cj0_tot / ((1 + max(Vb - Varg_d, -0.5) / psi0)^mj);
end