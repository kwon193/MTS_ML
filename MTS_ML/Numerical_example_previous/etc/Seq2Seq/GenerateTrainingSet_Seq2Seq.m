% Generate trainning set from solution using conventional MTS method
switch DataSet_opt
    case 1 % input: external loading / output: Lagrange multipliers
        SingleNN = 1;
        x_Train = fext(time_lambda(1:end));
        L_Train = lambda_history(1:end,:);
    case 2 % input: external loading / output: displacements on interface
        SingleNN = 1;
        x_Train = fext(time_lambda(1:end));
        dIa1 = (abs(ca)*da_history(1:end,:)')';
        dIb1 = (abs(cb)*db_history(1:mAB:end,:)')';
        L_Train = (dIa1+dIb1)/2;
    case 3 % input: external loading / output: velocities on interface
        SingleNN = 1;
        x_Train = fext(time_lambda(1:end));
        vIa1 = (abs(ca)*va_history(1:end,:)')';
        vIb1 = (abs(cb)*vb_history(1:mAB:end,:)')';
        L_Train = (vIa1+vIb1)/2;
    case 4 % input: external loading / output: accelerations on interface
        SingleNN = 1;
        x_Train = fext(time_lambda(1:end));
        aIa1 = (abs(ca)*aa_history(1:end,:)')';
        aIb1 = (abs(cb)*ab_history(1:mAB:end,:)')';
        L_Train = (aIa1+aIb1)/2;
end