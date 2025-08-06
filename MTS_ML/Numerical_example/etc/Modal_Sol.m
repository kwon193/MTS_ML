% Compute modal solution only for sine forcing functions

Modal_Sol_opt = Modal_Sol_opt & strcmp(force_type,"sine");
if Modal_Sol_opt
    % Modal decomposition
    [nfreq,zeta,mode_shape]=modal(full(M), full(D), full(K));
    nomega = nfreq*2*pi;
    
    % Modal superposition
    time_mode = (0:dta:T)';
    [ug_mode,ugdot_mode,ugddot_mode] = MDOF_exact(time_mode,nomega,mode_shape,d,v,Amp,wfreq,Set_load);
    ug_mode = ug_mode(:,Nset_Save_d);
    ugdot_mode = ugdot_mode(:,Nset_Save_v);
    ugddot_mode = ugddot_mode(:,Nset_Save_a);
end