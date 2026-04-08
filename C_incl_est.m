function[C_incl] = C_incl_est(Einc, nu_inc)
Ginc = Einc/(2*(1 + nu_inc));
S_incl = [1/Einc,-nu_inc/Einc,-nu_inc/Einc,0,0,0;
    -nu_inc/Einc,1/Einc,-nu_inc/Einc,0,0,0;
    -nu_inc/Einc,-nu_inc/Einc,1/Einc,0,0,0;
    0,0,0,1/Ginc,0,0;
    0,0,0,0,1/Ginc,0;
    0,0,0,0,0,1/Ginc];
C_incl = inv(S_incl);