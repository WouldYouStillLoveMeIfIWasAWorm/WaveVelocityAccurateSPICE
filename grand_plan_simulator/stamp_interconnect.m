function [Y, J] = stamp_interconnect(Y, J, line, V_prev, dt)
    
    % 2-terminal device on the global mesh 
    % inputs to the function are:
    % Vin, Vout previously
    % nodes Nnear, Nfar
    % dt
    % params R_mat, L_mat, C_mat, G_mat, l
    
    % the idea is that if we have coupled interconnects running parallel, say
    % one runs for l and the other for 2l, then the modelling is essentially
    % coupled system for l length, then the shorter one terminates however and
    % we take the longer one from there separately 
    % we will use pi model as it is symmetric when looking into from either end
    
    nA = line.nNear;
    nB = line.nFar;
    
    G_half = (0.5*line.C*line.dz)/dt;
    
    Y(nA,nA) = Y(nA,nA) + G_half;
    Y(nB,nB) = Y(nB,nB) + G_half;
    J(nA) = J(nA) + G_half*V_prev(nA);
    J(nB) = J(nB) + G_half*V_prev(nB);
    
    J(nA) = J(nA) - line.I_next(1);
    J(nB) = J(nB) + line.I_next(end);

end
