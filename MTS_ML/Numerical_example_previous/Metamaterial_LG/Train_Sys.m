%% Split SDOF
% Properties
load("Make_MK/FE2dB3-Dynamic_RE_Structure1-remove-INP.mat");

    GammaA = zeros(size(Ma,1),1); GammaA(1:3:end,1) = 1;
    GammaB = zeros(size(Mb,1),1); GammaB(1:3:end,1) = 1;
    MGammaA = Ma(doffreeA,:)*GammaA; MGammaB = Mb(doffreeB,:)*GammaB;


    Ma = Ma(doffreeA,doffreeA); Da = Da(doffreeA,doffreeA); Ka = Ka(doffreeA,doffreeA); ca = ca(Idoffree,doffreeA); fa = fa(doffreeA);
    Mb = Mb(doffreeB,doffreeB); Db = Db(doffreeB,doffreeB); Kb = Kb(doffreeB,doffreeB); cb = cb(Idoffree,doffreeB); fb = fb(doffreeB);
    dofspecA = full(dofspecA); dofspecB = full(dofspecB);
    S2WAdof = unique([3*S2WA-2 3*S2WA-1 3*S2WA]); S2WBdof = unique([3*S2WB-2 3*S2WB-1 3*S2WB]);
    temp = zeros(length(doffreeA) + length(dofspecA),1); temp(Set_load_A) = 1; Set_load_A = find(temp(doffreeA));
    temp = zeros(length(doffreeB) + length(dofspecB),1); temp(Set_load_B) = 1; Set_load_B = find(temp(doffreeB));
    temp = zeros(length(doffree) + length(dofspec),1); temp(S2WAdof) = 1; S2WAdof = find(temp(doffree));
    temp = zeros(length(doffree) + length(dofspec),1); temp(S2WBdof) = 1; S2WBdof = find(temp(doffree));

    M = M(doffree,doffree); D = D(doffree,doffree); K = K(doffree,doffree);
    Set_load = unique([S2WAdof(Set_load_A); S2WBdof(Set_load_B)]);

    na = size(Ma,1); nb = size(Mb,1); nI = size(ca,1); n = size(M,1);
    [~,Idof_A] = find(ca); [~,Idof_B] = find(cb);
    Adof_A = (1:na)'; Adof_A(Idof_A) = []; Bdof_B = (1:nb)'; Bdof_B(Idof_B) = [];
    Manode = full(sum(Ma))';  Mbnode = full(sum(Mb))';
    MIanode = abs(ca)*Manode; MIbnode = abs(cb)*Mbnode;
    MInode = (MIanode.*MIbnode)./(MIanode+MIbnode);
    
    MGammaAA = MGammaA(Adof_A); MGammaBB = MGammaB(Bdof_B);

    % check if matrix is symmetric and positive definite
    if all(eig(full(Ka))>0)
        ParaA.isposdef = 1; % positive definite matrix
    else
        ParaA.isposdef = 0; % semi-positive definite matrix
    end
    if all(eig(full(Kb))>0)
        ParaB.isposdef = 1; % positive definite matrix
    else
        ParaB.isposdef = 0; % semi-positive definite matrix
    end
% external force
force_type = 'Random';
switch force_type
    case 'sine'
        wf = 2*pi*10; p0 = 1;
        fext = @(t) p0*sin(wf*t);
        Amp = p0*ones(1,length(Set_load));
        wfreq = wf*ones(1,length(Set_load));
    case 'chirp'
        f0 = 0; t1 = 1; f1 = 10; p0 = 1;
        fext = @(t) p0*chirp(t,f0,t1,f1);
    case 'Smoothstep'
        t0 = 0.01; t1 = 1;
        p0 = 0; p1 = 1;
        fext = @(t) p0*heaviside(t0-t) + p1*(3*((t-t0)/(t1-t0)).^2-2*((t-t0)/(t1-t0)).^3).*heaviside(t1-t).*heaviside(t-t0) + p1*heaviside(t-t1);
    case 'Smootherstep'
        t0 = 0.01; t1 = 1;
        p0 = 0; p1 = 1;
        fext = @(t) p0*heaviside(t0-t) + p1*(6*((t-t0)/(t1-t0)).^5 - 15*((t-t0)/(t1-t0)).^4 + 10*((t-t0)/(t1-t0)).^3).*heaviside(t1-t).*heaviside(t-t0) + p1*heaviside(t-t1);
    case 'Elcentro'
        load('../etc/Earthquake/elcentro.mat');
        data_history = e;
        gain = 1;
        fext = @(t) gain*Earthquake(t,data_history);
    case 'Kobe'
        load('../etc/Earthquake/kobe.mat');
        data_history = k;
        gain = 1;
        fext = @(t) gain*Earthquake(t,data_history);
    case 'Northrdg'
        load('../etc/Earthquake/northrdg.mat');
        data_history = n;
        gain = 1;
        fext = @(t) gain*Earthquake(t,data_history);
    case 'RandomSine'
        freqmin = 1; freqmax = 50;
        freq = (freqmax-freqmin)*rand(1)+freqmin;
        wf = 2*pi*10*freq; p0 = 1;
        fext = @(t) p0*sin(wf*t);
        Amp = p0*ones(1,length(Set_load));
    case 'Random'
        T_wgn = 60; dt_wgn = 1/50;
        data_history = 0:dt_wgn:T_wgn;
        data_history(2,:) = wgn(length(data_history),1,0)';
        gain = 1;
        fext = @(t) gain*Earthquake(t,data_history);
    case 'Random1'
        T_wgn = 60; dt_wgn = 1/50;
        data_history = 0:dt_wgn:T_wgn;
        data_history(2,:) = wgn(length(data_history),1,0,1,1)';
        gain = 1;
        fext = @(t) gain*Earthquake(t,data_history);
    case 'Random2'
        T_wgn = 60; dt_wgn = 1/50;
        data_history = 0:dt_wgn:T_wgn;
        data_history(2,:) = wgn(length(data_history),1,0,2,2)';
        gain = 1;
        fext = @(t) gain*Earthquake(t,data_history);
    case 'Random3'
        T_wgn = 60; dt_wgn = 1/50;
        data_history = 0:dt_wgn:T_wgn;
        data_history(2,:) = wgn(length(data_history),1,0,3,3)';
        gain = 1;
        fext = @(t) gain*Earthquake(t,data_history);
end
    switch 1
        case 1
            Set_load_A = (1:na)'; Set_load_B = (1:nb)';
            Load_A = @(t) -MGammaA*fext(t); Load_B = @(t) -MGammaB*fext(t);
            ParaA.Set_load_AA = (1:na-nI)'; ParaB.Set_load_BB = (1:nb-nI)';
            ParaA.Load_AA = @(t) -MGammaAA*fext(t);
            ParaB.Load_BB = @(t) -MGammaBB*fext(t);
        case 2
            Set_load = find(abs(nodes(:,1)-min(nodes(:,1)))<1e-7);
            % Set_load = find(abs(nodes(:,2)-max(nodes(:,2)))<1e-7);
            Set_load = find(abs(nodes(:,2)-max(nodes(:,2)))<1e-7 & nodes(:,1) > 800 );
            Set_load_A = full(unique(W2SA(Set_load)));
            Load_A = @(t) fext(t); Load_B = @(t) fext(t);
            ParaA.Load_AA = @(t) fext(t); ParaB.Load_BB = @(t) fext(t);
            if Set_load_A == 0
                Set_load_A = [];
                ParaA.Set_load_AA = [];
            else
                tempp = zeros(size(GammaA,1),1); tempp(3*Set_load_A-2,1) = 1;
                tempp = tempp(doffreeA);
                Set_load_A = find(tempp==1);
                ParaA.Set_load_AA = find(tempp(Adof_A)==1);
            end
            Set_load_B = full(unique(W2SB(Set_load)));
            if Set_load_B == 0
                Set_load_B = [];
                ParaB.Set_load_BB = [];
            else
                tempp = zeros(size(GammaB,1),1); tempp(3*Set_load_B-2,1) = 1;
                tempp = tempp(doffreeB);
                Set_load_B = find(tempp==1);
                ParaB.Set_load_BB = find(tempp(Bdof_B)==1);
            end
    end
    fa0 = fa; fa0(Set_load_A) = Load_A(0);
    fb0 = fb; fb0(Set_load_B) = Load_B(0);
% Initial conditions
d = 0*ones(na+nb-nI,1); v = zeros(na+nb-nI,1);
% d(S2WAdof) = da_history(end,:); d(S2WBdof) = db_history(end,:); 
% v(S2WAdof) = va_history(end,:); v(S2WBdof) = vb_history(end,:);
% Time duraction & time-step & time-step ratio
T = 60;
T = 1;
dta = 1/600; mAB = 1;
T = 3;
dta = 1/200;

Nset_Save_da = 1:na; Nset_Save_va = 1:na; Nset_Save_aa = 1:na;
Nset_Save_db = 1:nb; Nset_Save_vb = 1:nb; Nset_Save_ab = 1:nb;
Nset_Save_lambda = 1:nI;

Nset_Save_d = 1:n; Nset_Save_v = 1:n; Nset_Save_a = 1:n;