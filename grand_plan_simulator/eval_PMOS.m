function [Isd, gmf, gmr, gmbf, gmbr, gsd, Csg, Cdg, Cbg, Cbs, Cbd] = eval_PMOS(Vg, Varg_d, Varg_s, Vb, W, L)

    % default arguments
    if nargin < 5
        W = 500e-9; 
    end
    if nargin < 6
        L = 50e-9;  
    end

    % assuming symmetric P-MOSFET, if source is higher potential than drain, then normal model
    % but if less, then invert roles for the sake of this function and remember that
    if Varg_s >= Varg_d
        conv_sign = 1;
        Vd = Varg_d;
        Vs = Varg_s;
    else
        % our function uses opposite convention, and we account for that so that we get Vsd >= 0 internally
        Vd = Varg_s;
        Vs = Varg_d;
        conv_sign = -1;
    end

    mu_p = 0.010; % m^2/V.s hole mobility
    C_ox = 0.016; % F/m^2 oxide capacitance per area
    K = mu_p*C_ox*W/L;
    Vth_0 = 0.3; % intrinsic threshold (V)
    gamma = 0.2; % part of Vth equation
    phi = 0.3; % part of Vth equation 
    lambda = 0.10; % channel length modulation, small device so more effect
    small_constant = 1e-12;

    % PMOS modelling 
    Vsg = Vs - Vg;
    Vsd = Vs - Vd;
    Vbs = Vb - Vs;

    sqrt_term = sqrt(max(2*phi + Vbs, 1e-6));
    Vth = Vth_0 + gamma*(sqrt_term - sqrt(2*phi));
    eta = gamma / (2 * sqrt_term);
    Vod = Vsg - Vth;

    % Some capacitances 
    Cox_tot = C_ox*W*L; % in Farad, between gate and body
    Cov = 0.1e-9; % F/m, The gate has physical overlap with source and drain (equal both sides this model assumes)
    Cov_tot = Cov*W;
    
    if Vod > 0
        if Vsd >= Vod 

            % saturation mode
            Isd = (K/2)*(1 + lambda*Vsd)*Vod^2; % positive magnitude; cur_sign applied at end
            gmf = (2*Isd/Vod)*(1 + conv_sign)/2; % if normal convention, conductance multiplying (Vs - Vg)
            gmr = (2*Isd/Vod)*(1 - conv_sign)/2; % if inverse convention, conductance multiplying (Vd - Vg)
            gsd = abs(lambda*Isd/(1 + lambda*Vsd)); 

            % remember, the upper script doesn't know that the solver flipped the convention
            Csg = Cov_tot + (1 + conv_sign)*(2/3)*Cox_tot/2; % if cur_sign = 1, then additional, else not
            Cdg = Cov_tot + (1 - conv_sign)*(2/3)*Cox_tot/2; % similar idea, opposite direction 
            Cbg = 0; % Channel shields it 

        else 

            % triode mode
            Isd = K*(Vod*Vsd - (Vsd^2)/2)*(1 + lambda*Vsd); 
            gmf = K*Vsd*(1 + lambda*Vsd)*(1 + conv_sign)/2;
            gmr = K*Vsd*(1 + lambda*Vsd)*(1 - conv_sign)/2;
            gsd = abs(K*((Vod - Vsd)*(1 + lambda*Vsd) + lambda*(Vod*Vsd - (Vsd^2)/2)));

            % both same anyways
            Csg = Cov_tot + 0.5*Cox_tot;
            Cdg = Cov_tot + 0.5*Cox_tot;
            Cbg = 0; % Channel shields it 

        end

        gmbf = gmf * eta;
        gmbr = gmr * eta;
    else 

        % not enough gate voltage
        Isd = 0;
        gmf  = small_constant*(1 + conv_sign)/2; % non-zero for solver stability
        gmr  = small_constant*(1 - conv_sign)/2;
        gmbf = small_constant*(1 + conv_sign)/2;
        gmbr = small_constant*(1 - conv_sign)/2;
        gsd  = small_constant;

        Csg = Cov_tot;
        Cdg = Cov_tot;
        Cbg = Cox_tot;

    end

    Isd = Isd * conv_sign;

    % Source/drain junction depletion capacitances (mapped to unswapped outer pins)
    Cj0_tot = 0.45e-9 * W; % Combined area + sidewall zero-bias junction cap (F)
    psi0    = 0.85;        % Built-in junction potential (V)
    mj      = 0.45;        % Junction grading coefficient
    Cbs = Cj0_tot / ((1 + max(Vb - Varg_s, -0.5) / psi0)^mj);
    Cbd = Cj0_tot / ((1 + max(Vb - Varg_d, -0.5) / psi0)^mj);

end