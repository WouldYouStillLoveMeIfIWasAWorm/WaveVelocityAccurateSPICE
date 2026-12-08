function [Y, J] = stamp_MOSFET(Y, J, nodes, params, V_prev, dt)
% STAMP_MOSFET Stamps a 4-terminal SPICE-convention MOSFET into global modified nodal analysis MNA (Y*V_next = J).
%
% Inputs:
%   Y, J   : Global nodal admittance matrix [N x N] and RHS current vector [N x 1]
%   nodes  : [nG, nD, nS, nB] 1-based node indices (use 0 for ground if omitted)
%   params : struct or vector from model_NMOS / model_PMOS:
%            [Ids, gmf, gmr, gmbf, gmbr, gds, Cgs, Cgd, Cgb, Csb, Cdb]
%   V_prev : [N x 1] node voltages at current step t_n
%   dt     : time step (s)

    nG = nodes(1); nD = nodes(2); nS = nodes(3); nB = nodes(4);

    Ids  = params(1);
    gmf  = params(2);  gmr  = params(3);
    gmbf = params(4);  gmbr = params(5);
    gds  = params(6);
    Cgs  = params(7);  Cgd  = params(8);  Cgb = params(9);
    Csb  = params(10); Cdb  = params(11);

    Vg = V_prev(nG); Vd = V_prev(nD); Vs = V_prev(nS); Vb = V_prev(nB);

    % 1. Stamp the 5 terminal capacitors (Companion model: G_cap = C/dt, I_cap = G_cap * V_prev)
    caps = [nG, nS, Cgs;
            nG, nD, Cgd;
            nG, nB, Cgb;
            nS, nB, Csb;
            nD, nB, Cdb];

    for k = 1:5
        a = caps(k, 1);
        b = caps(k, 2);
        G_c = caps(k, 3) / dt;
        if G_c > 0
            Y(a, a) = Y(a, a) + G_c;
            Y(b, b) = Y(b, b) + G_c;
            Y(a, b) = Y(a, b) - G_c;
            Y(b, a) = Y(b, a) - G_c;

            I_hist = G_c * (V_prev(a) - V_prev(b));
            J(a) = J(a) + I_hist;
            J(b) = J(b) - I_hist;
        end
    end

    % 2. Stamp channel conductances (Ids flows INTO nD and OUT OF nS)
    % Forward & reverse gate transconductance
    Y(nD, nG) = Y(nD, nG) + (gmf - gmr);
    Y(nD, nS) = Y(nD, nS) - gmf;
    Y(nD, nD) = Y(nD, nD) + gmr;

    Y(nS, nG) = Y(nS, nG) - (gmf - gmr);
    Y(nS, nS) = Y(nS, nS) + gmf;
    Y(nS, nD) = Y(nS, nD) - gmr;

    % Forward & reverse body transconductance
    Y(nD, nB) = Y(nD, nB) + (gmbf - gmbr);
    Y(nD, nS) = Y(nD, nS) - gmbf;
    Y(nD, nD) = Y(nD, nD) + gmbr;

    Y(nS, nB) = Y(nS, nB) - (gmbf - gmbr);
    Y(nS, nS) = Y(nS, nS) + gmbf;
    Y(nS, nD) = Y(nS, nD) - gmbr;

    % Channel output conductance gds between nD and nS
    Y(nD, nD) = Y(nD, nD) + gds;
    Y(nD, nS) = Y(nD, nS) - gds;
    Y(nS, nD) = Y(nS, nD) - gds;
    Y(nS, nS) = Y(nS, nS) + gds;

    % 3. Stamp equivalent DC-anchor current source I_eq
    I_lin_prev = gmf*(Vg - Vs) - gmr*(Vg - Vd) ...
               + gmbf*(Vb - Vs) - gmbr*(Vb - Vd) ...
               + gds*(Vd - Vs);
    I_eq = Ids - I_lin_prev;

    J(nD) = J(nD) - I_eq;
    J(nS) = J(nS) + I_eq;
end