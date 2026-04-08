%--------Mean field homogenization Mori Tanaka-----------------------------
%------------------------mixed inclusion profiles--------------------------
clc; clear; close all; 
%----properties of the inclusion-------------------------------------------
E1inc = 207e9;
E2inc = 20.7e9;
G12inc = 27.6e9;
G23inc = 6.89e9;
nu12inc = 0.2;
nu23inc =  0.3;
%-----properties of the matrix --------------------------------------------
Em = 3.2e9; 
nu_m = 0.35;
%--------------------------------------------------------------------------
I = [1 0 0 0 0 0; 0 1 0 0 0 0; 0 0 1 0 0 0; 0 0 0 1 0 0; 0 0 0 0 1 0; 0 0 0 0 0 1];
%------------stiffness matrix of the inclusion and matrix------------------
[C_incl] = C_ortho_incl_est(E1inc, E2inc, G12inc, G23inc, nu12inc, nu23inc);
[C_matrix] = C_matrix_est(Em, nu_m);
%--------------------------------------------------------------------------
[Eshelby_inf_cyl] = infcyl_incl(nu_m);
%-----strain concentration tensor for inf_cyl inclusion--------------------
A_infcyl = inv((I + Eshelby_inf_cyl*inv(C_matrix)*(C_incl - C_matrix)));
%--------------------------------------------------------------------------
fincl = 0.6; fmat = 0.4;  
%--------infcyl inclusion homogenization-----------------------------------
C_homog_infcyl = (fmat*C_matrix + fincl*C_incl*A_infcyl)*inv((fmat*I + fincl*A_infcyl));
S_homog_infcyl = inv(C_homog_infcyl);
% C_dil_infcyl = (C_matrix + fincl*(C_incl*A_infcyl - C_matrix));
% S_dil_infcyl = inv(C_dil_infcyl);
% [Ex, Ey, Ez, Gyz, Gxz, G, nuxy] = properties_extract(S_homog_infcyl);
% [Ex, Ey, Gxy, nuxy] = properties_extract(S_homog_infcyl);
[Ex, Ey, Ez, nuxy, nuyz, nuxz, Gyz, Gxz, Gxy] = properties_extract(S_homog_infcyl);
%--------------------------------------------------------------------------

