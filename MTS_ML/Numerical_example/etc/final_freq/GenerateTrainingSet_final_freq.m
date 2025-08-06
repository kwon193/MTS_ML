% Generate trainning set from solution using conventional MTS method
x_Train = fext(time_lambda(1:end));
L_Train = lambda_history(1:end,:);
T_array = time_lambda;