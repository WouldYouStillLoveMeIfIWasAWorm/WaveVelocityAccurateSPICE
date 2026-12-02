clc;
clear variables;
close all;

L = 0.25e-6;
C = 0.5e-9;
Cc = 0.25e-9;
K = Cc/(C+Cc);
M = K*L;

vp = sqrt(1/(L*C)); 
Zline = sqrt(L/C);

L_mat = [L M; 
         M L];

C_mat = [C+Cc -Cc; 
        -Cc C+Cc];

LC_mat = L_mat*C_mat;

Zsys_mat = sqrtm(LC_mat)/C_mat;
Ysys_mat = inv(Zsys_mat);
Zground = 1/(Ysys_mat(1,1)+Ysys_mat(1,2));
Zbridge = -1/Ysys_mat(1,2);

vp_mat = inv(sqrtm(LC_mat));

T_mat = [1 1;
         1 -1];

vp_transformed_mat = inv(sqrtm(T_mat*LC_mat/T_mat));