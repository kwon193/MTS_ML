%% 3DOF
% Properties
load("Make_MK/ThreeDOF-MCK_sub.mat");
load("Make_MK/ThreeDOF-MCK.mat");

Ma = Ma(doffreeA,doffreeA); Da = Da(doffreeA,doffreeA); Ka = Ka(doffreeA,doffreeA); ca = ca(Idoffree,doffreeA); fa = fa(doffreeA);
Mb = Mb(doffreeB,doffreeB); Db = Db(doffreeB,doffreeB); Kb = Kb(doffreeB,doffreeB); cb = cb(Idoffree,doffreeB); fb = fb(doffreeB);
Mc = Mc(doffreeC,doffreeC); Dc = Dc(doffreeC,doffreeC); Kc = Kc(doffreeC,doffreeC); cc = cc(Idoffree,doffreeC); fc = fc(doffreeC);
dofspecA = full(dofspecA); dofspecB = full(dofspecB); dofspecC = full(dofspecC);
S2WAdof = S2WA; S2WBdof = S2WB; S2WCdof = S2WC;
temp = zeros(length(doffreeA) + length(dofspecA),1); temp(Set_load_A) = 1; Set_load_A = find(temp(doffreeA));
temp = zeros(length(doffreeB) + length(dofspecB),1); temp(Set_load_B) = 1; Set_load_B = find(temp(doffreeB));
temp = zeros(length(doffreeB) + length(dofspecB),1); temp(Set_load_C) = 1; Set_load_C = find(temp(doffreeC));
temp = zeros(length(doffree) + length(dofspec),1); temp(S2WAdof) = 1; S2WAdof = find(temp(doffree));
temp = zeros(length(doffree) + length(dofspec),1); temp(S2WBdof) = 1; S2WBdof = find(temp(doffree));
temp = zeros(length(doffree) + length(dofspec),1); temp(S2WCdof) = 1; S2WCdof = find(temp(doffree));

na = size(Ma,1); nb = size(Mb,1); nc = size(Mc,1); nI = size(ca,1); n = size(Mfree,1);
[~,Idof_A] = find(ca); [~,Idof_B] = find(cb); [~,Idof_C] = find(cc);
Adof_A = (1:na)'; Adof_A(Idof_A) = []; Bdof_B = (1:nb)'; Bdof_B(Idof_B) = []; Cdof_C = (1:nc)'; Cdof_C(Idof_C) = [];
Manode = full(sum(Ma))';  Mbnode = full(sum(Mb))';  Mcnode = full(sum(Mc))';
MIanode = abs(ca)*Manode; MIbnode = abs(cb)*Mbnode; MIcnode = abs(cc)*Mcnode;
MInode = (MIanode.*MIbnode.*MIcnode)./(MIanode+MIbnode+MIcnode);

NNnet.Pre_sub = [0 1 0; % row: target subdomain / column: neighbor subdomain
                 0 0 1  % 1 - imposing continuity of all kinematic quantities (like prescribing motion)
                 0 0 0];
% 
% NNnet.Pre_sub = [0 0 1; 
%                  1 0 0  
%                  0 0 0];

% external force
force_type = 'sine4';
switch force_type
    case 'sine'
        wf = 2*pi; p0 = 1;
        fext = @(t) p0*sin(wf*t);
        % Amp = p0*ones(1,length(Set_load));
        % wfreq = wf*ones(1,length(Set_load));
    case 'sine2'
        wf = pi; p0 = 1;
        fext = @(t) p0*sin(wf*t);
    case 'sine3'
        wf = 2*pi; p0 = sqrt(2);
        fext = @(t) p0*sin(wf*t);
    case 'sine4'
        wf = 4*pi; p0 = 1;
        fext = @(t) p0*sin(wf*t);
    case 'chirp'
        f0 = 0; t1 = 10; f1 = 1; p0 = 1;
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
        gain = 0.4;
        fext = @(t) gain*Earthquake(t,data_history);
    case 'Kobe'
        load('../etc/Earthquake/kobe.mat');
        data_history = k;
        gain = 0.4;
        fext = @(t) gain*Earthquake(t,data_history);
    case 'Northrdg'
        nn = n;
        load('../etc/Earthquake/northrdg.mat');
        data_history = n;
        n = nn;
        gain = 0.4;
        fext = @(t) gain*Earthquake(t,data_history);
    case 'Random'
        rng(10)
        T_wgn = 60; dt_wgn = 1/50;
        data_history = 0:dt_wgn:T_wgn;
        data_history(2,:) = wgn(length(data_history),1,0)';
        gain = 1;
        fext = @(t) gain*Earthquake(t,data_history);
end
    Set_load_A = [2]; Set_load_B = []; Set_load_C = [];
    Set_load = [n];
    Load_A = @(t) fext(t); Load_B = @(t) fext(t); Load_C = @(t) fext(t);
    Load = @(t) fext(t);
    ParaA.Set_load_AA = 1; ParaB.Set_load_BB = []; ParaC.Set_load_CC = [];
    ParaA.Load_AA = @(t) fext(t);
    ParaB.Load_BB = @(t) fext(t);
    ParaB.Load_CC = @(t) fext(t);
    fa0 = fa; fa0(Set_load_A) = Load_A(0);
    fb0 = fb; fb0(Set_load_B) = Load_B(0);    
    fc0 = fc; fc0(Set_load_C) = Load_C(0); 
    f0 = sparse(n,1); f0(Set_load) = Load(0);
    
% Initial conditions
d = 0*ones(n,1); v = zeros(n,1);
da0 = d(S2WAdof); va0 = v(S2WAdof); db0 = d(S2WBdof); vb0 = v(S2WBdof); dc0 = d(S2WCdof); vc0 = v(S2WCdof);
% Time duraction & time-step & time-step ratio
T = 20;
dta = 1/10; mAB = 2; mAC = 5;
% dta = 1/12.5; mAB = 2; mAC = 4;

Nset_Save_da = 1:na; Nset_Save_va = 1:na; Nset_Save_aa = 1:na;
Nset_Save_db = 1:nb; Nset_Save_vb = 1:nb; Nset_Save_ab = 1:nb;
Nset_Save_dc = 1:nc; Nset_Save_vc = 1:nc; Nset_Save_ac = 1:nc;
Nset_Save_lambda = 1:nI;

Nset_Save_d = 1:n; Nset_Save_v = 1:n; Nset_Save_a = 1:n;

d0 = d; v0 = v;
a0=Mfree\(f0 - Cfree*v0 - Kfree*d0);
