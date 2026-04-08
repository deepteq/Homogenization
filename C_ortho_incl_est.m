function[C_incl] = C_ortho_incl_est(E1inc, E2inc, G12inc, G23inc, nu12inc, nu23inc)
%Ginc = Einc/(2*(1 + nu_inc));
S_incl = [1/E1inc, -nu12inc/E1inc, -nu12inc/E1inc,  0,  0,  0;
    -nu12inc/E1inc,  1/E2inc,   -nu23inc/E2inc,     0,  0,  0;
    -nu12inc/E1inc, -nu23inc/E2inc, 1/E2inc,        0,  0,  0;
          0,            0,            0,      1/G23inc, 0,  0;
          0,            0,            0,            0, 1/G12inc,0;
          0,            0,            0,            0,  0, 1/G12inc];
C_incl = inv(S_incl);