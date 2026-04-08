function[C_matrix] = C_matrix_est(Em, nu_m)
Gm = Em/(2*(1 + nu_m));
S_matrix = [1/Em,-nu_m/Em,-nu_m/Em,0,0,0;-nu_m/Em,1/Em,-nu_m/Em,0,0,0;-nu_m/Em,-nu_m/Em,1/Em,0,0,0;0,0,0,1/Gm,0,0;0,0,0,0,1/Gm,0;0,0,0,0,0,1/Gm];
C_matrix = inv(S_matrix);