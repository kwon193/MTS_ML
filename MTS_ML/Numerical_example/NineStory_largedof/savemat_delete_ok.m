Sys
Initialization_MTS

% Generate solutions using conventional MTS
ElapsedTime_all = [];
ElapsedTime_NN_all = [];
Iternum = 10;
for rp = 1:Iternum
    Select_MTS
    
    ElapsedTime_all{rp} = ElapsedTime;

    if rp == 1; rpmin = rp; totalmin = ElapsedTime_all{rp}.Total; end
    if ElapsedTime_all{rp}.Total < totalmin; rpmin = rp;totalmin = ElapsedTime_all{rp}.Total; end
end
ElapsedTime_all{rpmin}

save(strcat('Data_MTS_VCDC.mat'), ...
    'time_dta','time_dtb','time_lambda','da_history','va_history','aa_history','db_history','vb_history','ab_history','lambda_history','ElapsedTime')

