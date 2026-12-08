function [Y, J] = stamp_interconnect(Y, J, nodes, params, V_prev, dt)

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

