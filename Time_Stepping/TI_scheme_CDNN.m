function [time_dt,d_history,v_history,a_history,ElapsedTime] = ...
            TI_scheme_CDNN(TI_type, Para,dt,T, ... % Type / parameters / time step size / total time
            M,C,K, ... % Matrix
            NNnet, ... % Neural Network for acceleration
            Set_load,Load, ...% Force function
            d0,v0,a0, ... % initial conditions
            Nset_Save_d,Nset_Save_v,Nset_Save_a,solve_opt, save_freq) % save data
%% Encompass GS4 with ANN
% S.B. Kwon (02/20/25)
% solve_opt: 0-LU / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix
TOL = 1e-12; MAXIT = 100;

if nargin < 18; save_freq = 1; end

% Size of matrix
n = size(M,1);

% Time step	
num_t=round(T/dt);

time_dt = (0:save_freq:num_t)'*dt;

% Initial matrix (Save data)
d_history = zeros(length(time_dt),length(Nset_Save_d));
v_history = zeros(length(time_dt),length(Nset_Save_v));
a_history = zeros(length(time_dt),length(Nset_Save_a));

cnt = 1;
d_history(cnt,:) = d0(Nset_Save_d);
v_history(cnt,:) = v0(Nset_Save_v);
a_history(cnt,:) = a0(Nset_Save_a);

% initial condition
d=d0; v=v0; a=a0;
if issparse(M); f = sparse(n,1); else; f = zeros(n,1); end
f(Set_load) = Load(0);

tic;
if ~isdiag(M)
    M_vec = (sum(M))';
else
    M_vec = diag(M);
end
ElapsedTime.Time_ini = toc;
%%
d_old = 0;
ElapsedTime.Time = 0;
for step=1:num_t
    tic;
    %{    
    v_new = v + dt*a;
    d_new = d + dt*v + dt^2/2*a;
    v = v_new; d = d_new;

    f(Set_load) = Load(step*dt);
    a_int = (f - C*v - K*d)./M_vec;

    a = double(predict(NNnet.net,[a_int,v,d]));
    %}

    f(Set_load) = Load((step-1)*dt);
    a_int = (f - C*v - K*d)./M_vec;
    a = (double(predict(NNnet.net,NNnet.Inputalpha.*[a_int,v,d]+NNnet.Inputbeta))-NNnet.Outputbeta)./NNnet.Outputalpha;    
    d_new = a*dt^2 + 2*d - d_old;
    v_new = (d_new-d)/dt;
    d_old = d; d = d_new; v = v_new;
    Time_loop = toc;

    % Save the data   
    if mod(step,save_freq)==0
        cnt = cnt + 1;            
        d_history(cnt,:) = d(Nset_Save_d);
        v_history(cnt,:) = v(Nset_Save_v);
        a_history(cnt,:) = a(Nset_Save_a);
    end
    ElapsedTime.Time = ElapsedTime.Time + Time_loop;
end
ElapsedTime.Total = ElapsedTime.Time_ini + ElapsedTime.Time;