function [time_dt,d_history,v_history,a_history,ElapsedTime] = ...
            TI_scheme(TI_type, Para,dt,T, ... % Type / parameters / time step size / total time
            M,C,K, ... % Matrix
            Set_load,Load, ...% Force function
            d0,v0,a0, ... % initial conditions
            Nset_Save_d,Nset_Save_v,Nset_Save_a,solve_opt, save_freq) % save data
%% Encompass GS4
% S.B. Kwon (06/26/24)
% solve_opt: 0-LU / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix
TOL = 1e-12; MAXIT = 100;

if nargin < 17; save_freq = 1; end

if ~isfield(Para,'show_sub_stage_opt'); Para.show_sub_stage_opt = 0; end % 1: show / 0: off

% Size of matrix
n = size(M,1);

% Time step	
num_t=round(T/dt);

if Para.show_sub_stage_opt == 0
    time_dt = (0:save_freq:num_t)'*dt;
else
    time_dt = [0; reshape((((save_freq:save_freq:num_t)'*dt-dt)+Para.g*dt)',[],1)];
end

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

[Mat, Para, Fvalue, ElapsedTime.Time_ini] = ...
            feval(strcat(TI_type,'_ini'),Para,dt, ... % parameters / time step size
            M,C,K, ...
            solve_opt);

%%
ElapsedTime.Time = 0;
for step=1:num_t
    [d,v,a,f,Time_loop,d_int,v_int,a_int] = ...
            feval(strcat(TI_type,'_loop'),Para,dt, ... % parameters / time step size
            Mat, ... % Matrix
            M,C,K, ... % Matrix
            Set_load,Load, ...% Force function
            Fvalue,...%Force value
            d,v,a,f,step, ... % current state
            solve_opt, TOL, MAXIT);
    if Para.show_sub_stage_opt == 1
        d_allall = reshape([d_int; d],[n,Para.p]);
        v_allall = reshape([v_int; v],[n,Para.p]);
        a_allall = reshape([a_int; a],[n,Para.p]);
    end

    % Save the data   
    if mod(step,save_freq)==0
        cnt = cnt + 1;            
        if Para.show_sub_stage_opt == 0
            d_history(cnt,:) = d(Nset_Save_d);
            v_history(cnt,:) = v(Nset_Save_v);
            a_history(cnt,:) = a(Nset_Save_a);
        else
            for j = 1:Para.p
                posind = (cnt-2)*Para.p + 1 + j;
                d_history(posind,:) = d_allall(Nset_Save_d,j);
                v_history(posind,:) = v_allall(Nset_Save_v,j);
                a_history(posind,:) = a_allall(Nset_Save_a,j);
            end
        end
    end
    ElapsedTime.Time = ElapsedTime.Time + Time_loop;
end
ElapsedTime.Total = ElapsedTime.Time_ini + ElapsedTime.Time;