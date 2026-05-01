%% Initialization for MTS
% initial condition
da0 = d(S2WAdof); va0 = v(S2WAdof); db0 = d(S2WBdof); vb0 = v(S2WBdof); dc0 = d(S2WCdof); vc0 = v(S2WCdof);
% Initial Acceleration and Lambda Calculation
aa0 = Ma\(fa0 - Da*va0 - Ka*da0); % This is a0A_bar
ab0 = Mb\(fb0 - Db*vb0 - Kb*db0); % This is a0B_bar
ac0 = Mc\(fc0 - Dc*vc0 - Kc*dc0); % This is a0C_bar
Y0A = Ma\(ca'); Y0B = Mb\(cb'); Y0C = Mc\(cc'); H = (ca*Y0A+cb*Y0B+cc*Y0C);
lambdarhs = ca*aa0 + cb*ab0 + cc*ac0; lambda0 = H\lambdarhs;
aa0 = aa0 -Y0A*lambda0; ab0 = ab0 - Y0B*lambda0; ac0 = ac0 - Y0C*lambda0;
