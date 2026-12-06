function [Ids, gmf, gmr, gmbf, gmbr, gds, Cgs, Cgd, Cgb, Csb, Cdb] = params_NMOS(Vg, Varg_d, Varg_s, Vb, W, L)

    % default arguments
    if nargin < 5
        W = 500e-9; 
    end
    if nargin < 6
        L = 50e-9;  
    end

    % assuming symmetric N-MOSFET, if drain is higher potential than source, then normal model
    % but if less, then invert roles for the sake of this function and remember that
    if Varg_d >= Varg_s
        conv_sign = 1;
        Vd = Varg_d;
        Vs = Varg_s;
    else
        % our function uses opposite convention, and we account for that so that we get Vds >= 0 internally
        Vd = Varg_s;
        Vs = Varg_d;
        conv_sign = -1;
    end

    mu_n = 0.025; % m^2/V.s electron mobility
    C_ox = 0.016; % F/m^2 oxide capacitance per area
    K = mu_n*C_ox*W/L;
    Vth_0 = 0.3; % intrinsic threshold (V)
    gamma = 0.2; % part of Vth equation
    phi = 0.3; % part of Vth equation 
    lambda = 0.10; % channel length modulation, small device so more effect
    small_constant = 1e-12;

    % NMOS modelling 
    Vgs = Vg - Vs;
    Vds = Vd - Vs;
    Vsb = Vs - Vb;

    sqrt_term = sqrt(max(2*phi + Vsb, 1e-6));
    Vth = Vth_0 + gamma*(sqrt_term - sqrt(2*phi));
    eta = gamma / (2 * sqrt_term);
    Vod = Vgs - Vth;

    % Some capacitances 
    Cox_tot = C_ox*W*L; % in Farad, between gate and body
    Cov = 0.1e-9; % F/m, The gate has physical overlap with source and drain (equal both sides this model assumes)
    Cov_tot = Cov*W;
    
    if Vod > 0
        if Vds >= Vod 

            % saturation mode
            Ids = (K/2)*(1 + lambda*Vds)*Vod^2; % positive magnitude; cur_sign applied at end
            gmf = (2*Ids/Vod)*(1 + conv_sign)/2; % if normal convention, conductance multiplying (Vg - Vs)
            gmr = (2*Ids/Vod)*(1 - conv_sign)/2; % if inverse convention, conductance multiplying (Vg - Vd)
            gds = abs(lambda*Ids/(1 + lambda*Vds)); 

            % remember, the upper script doesn't know that the solver flipped the convention
            Cgs = Cov_tot + (1 + conv_sign)*(2/3)*Cox_tot/2; % if cur_sign = 1, then additional, else not
            Cgd = Cov_tot + (1 - conv_sign)*(2/3)*Cox_tot/2; % similar idea, opposite direction 
            Cgb = 0; % Channel shields it 

        else 

            % triode mode
            Ids = K*(Vod*Vds - (Vds^2)/2)*(1 + lambda*Vds); 
            gmf = K*Vds*(1 + lambda*Vds)*(1 + conv_sign)/2;
            gmr = K*Vds*(1 + lambda*Vds)*(1 - conv_sign)/2;
            gds = abs(K*((Vod - Vds)*(1 + lambda*Vds) + lambda*(Vod*Vds - (Vds^2)/2)));

            % both same anyways
            Cgs = Cov_tot + 0.5*Cox_tot;
            Cgd = Cov_tot + 0.5*Cox_tot;
            Cgb = 0; % Channel shields it 

        end

        gmbf = gmf * eta;
        gmbr = gmr * eta;
    else 

        % not enough gate voltage
        Ids = 0;
        gmf  = small_constant*(1 + conv_sign)/2; % non-zero for solver stability
        gmr  = small_constant*(1 - conv_sign)/2;
        gmbf = small_constant*(1 + conv_sign)/2;
        gmbr = small_constant*(1 - conv_sign)/2;
        gds  = small_constant;

        Cgs = Cov_tot;
        Cgd = Cov_tot;
        Cgb = Cox_tot;

    end

    Ids = Ids * conv_sign;

    % Source/drain junction depletion capacitances (mapped to unswapped outer pins)
    Cj0_tot = 0.45e-9 * W; % Combined area + sidewall zero-bias junction cap (F)
    psi0    = 0.85;        % Built-in junction potential (V)
    mj      = 0.45;        % Junction grading coefficient
    Csb = Cj0_tot / ((1 + max(Varg_s - Vb, -0.5) / psi0)^mj);
    Cdb = Cj0_tot / ((1 + max(Varg_d - Vb, -0.5) / psi0)^mj);

end