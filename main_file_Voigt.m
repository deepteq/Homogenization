%--------Mean field homogenization Mori Tanaka-----------------------------
%mixed inclusion profiles
clc; clear; close all; 
%----properties of the inclusion-------------------------------------------
Einc = 207e9;
nu_inc =  0.3;
%-----properties of the matrix --------------------------------------------
Em = 3.2e9; 
nu_m = 0.3;
%--------------------------------------------------------------------------
I = [1 0 0 0 0 0; 0 1 0 0 0 0; 0 0 1 0 0 0; 0 0 0 1 0 0; 0 0 0 0 1 0; 0 0 0 0 0 1];
%------------stiffness matrix of the inclusion and matrix------------------
[C_incl] = C_incl_est(Einc, nu_inc);
[C_matrix] = C_matrix_est(Em, nu_m);
%--------------------------------------------------------------------------
[Eshelby_inf_cyl] = infcyl_incl(nu_m);
%-----strain concentration tensor for inf_cyl inclusion--------------------
A_infcyl = inv((I + Eshelby_inf_cyl*inv(C_matrix)*(C_incl - C_matrix)));
%A_infcyl = inv(I + Eshelby_inf_cyl*((inv(C_matrix)*C_incl) - I)); % Qu 224
%--------------------------------------------------------------------------
fincl = 0.6; fmat = 0.4;  
%--------infcyl inclusion homogenization-----------------------------------
C_homog_infcyl = (fmat*C_matrix + fincl*C_incl*A_infcyl)*inv((fmat*I + fincl*A_infcyl));
S_homog_infcyl = inv(C_homog_infcyl);
% C_dil_infcyl = (C_matrix + fincl*(C_incl*A_infcyl - C_matrix));
% S_dil_infcyl = inv(C_dil_infcyl);
% [Ex, Ey, Ez, Gyz, Gxz, G, nuxy] = properties_extract(S_homog_infcyl);
% [Ex, Ey, Gxy, nuxy] = properties_extract(S_homog_infcyl);
% [Ex, Ey, Ez, nuxy, nuyz, nuxz, Gyz, Gxz, Gxy] = properties_extract(S_homog_infcyl);
%--------------------------------------------------------------------------

