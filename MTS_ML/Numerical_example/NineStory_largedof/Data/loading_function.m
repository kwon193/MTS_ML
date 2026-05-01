function load_func = loading_function(loading_type)
% discretized time history of external loading
% loading_type: type of loading
% time_history: discretized time history
    switch loading_type
        case 'sine'
            wf = 2*pi*10; p0 = 1;
            load_func = @(t) p0*sin(wf*t);
            Amp = p0*ones(1,length(Set_load));
            wfreq = wf*ones(1,length(Set_load));
        case 'chirp'
            f0 = 0; t1 = 1; f1 = 10; p0 = 1;
            load_func = @(t) p0*chirp(t,f0,t1,f1);
        case 'Smoothstep'
            t0 = 0.01; t1 = 1;
            p0 = 0; p1 = 1;
            load_func = @(t) p0*heaviside(t0-t) + p1*(3*((t-t0)/(t1-t0)).^2-2*((t-t0)/(t1-t0)).^3).*heaviside(t1-t).*heaviside(t-t0) + p1*heaviside(t-t1);
        case 'Smootherstep'
            t0 = 0.01; t1 = 1;
            p0 = 0; p1 = 1;
            load_func = @(t) p0*heaviside(t0-t) + p1*(6*((t-t0)/(t1-t0)).^5 - 15*((t-t0)/(t1-t0)).^4 + 10*((t-t0)/(t1-t0)).^3).*heaviside(t1-t).*heaviside(t-t0) + p1*heaviside(t-t1);
        case 'Elcentro'
            load('../etc/Earthquake/elcentro.mat');
            data_history = e;
            gain = 1;
            load_func = @(t) gain*Earthquake(t,data_history);
        case 'Kobe'
            load('../etc/Earthquake/kobe.mat');
            data_history = k;
            gain = 1;
            load_func = @(t) gain*Earthquake(t,data_history);
        case 'Northrdg'
            load('../etc/Earthquake/northrdg.mat');
            data_history = n;
            gain = 1;
            load_func = @(t) gain*Earthquake(t,data_history);
        case 'Random'
            T_wgn = 60; dt_wgn = 1/50;
            data_history = 0:dt_wgn:T_wgn;
            data_history(2,:) = wgn(length(data_history),1,0)';
            gain = 1;
            load_func = @(t) gain*Earthquake(t,data_history);
        case 'Random1'
            T_wgn = 60; dt_wgn = 1/50;
            data_history = 0:dt_wgn:T_wgn;
            data_history(2,:) = wgn(length(data_history),1,0,1,1)';
            gain = 1;
            load_func = @(t) gain*Earthquake(t,data_history);
        case 'Random2'
            T_wgn = 60; dt_wgn = 1/50;
            data_history = 0:dt_wgn:T_wgn;
            data_history(2,:) = wgn(length(data_history),1,0,2,2)';
            gain = 1;
            load_func = @(t) gain*Earthquake(t,data_history);
        case 'Random3'
            T_wgn = 60; dt_wgn = 1/50;
            data_history = 0:dt_wgn:T_wgn;
            data_history(2,:) = wgn(length(data_history),1,0,3,3)';
            gain = 1;
            load_func = @(t) gain*Earthquake(t,data_history);
    end
end

