% code for a 3DOF Problem
% 06-14-2023 by S.B. Kwon
% Ref: Large-scale real-time hybrid simulation of a three-story steel frame
% building with magneto-rheological dampers (2014)

clear all; %clc; close all; % clear all the existing variables (new start)


% doffree componenets
doffree = [2;3;4]; dofspec = 1;
M = diag([0,101,101,73.5]*1e3);
K = blkdiag(0,[1.577 -0.933 0.183; -0.933 1.139 -0.430; 0.183 -0.430 0.267])*1e5*1e3;

Ndoffree = length(doffree);
Mfree = M(doffree,doffree);
Kfree = K(doffree,doffree);

% Damping
zeta1 = 0.03;    nCutOff = 2;
[V,D] = eig(full(Kfree),full(Mfree)); % K*V = M*V*D // V'*K*V = D // V'*M*V = I
[omega,w_order] = sort(sqrt(diag(D))); mode_V = V(:,w_order);
fprintf('Natural frequencies are %4.3f, %3.2f, %3.2f Hz \n',omega(1:3)/2/pi)

RayDamp = [1, omega(1)^2; 1, omega(nCutOff)^2]\[2*zeta1*omega(1); 2*zeta1*omega(nCutOff)];
Cfree = Mfree*RayDamp(1) + Kfree*RayDamp(2);

%% checking mode shape
nodes = [0,0; 0,1; 0,2; 0,3]*2.29;
Nnodes = 4;

nodes_x = nodes(:,1); nodes_y = nodes(:,2);
scrsz = get(0,'ScreenSize'); figure('Position',scrsz);
magamp = 500;
Nmode = 3;
for modeind = 1:Nmode
    nodes_x(doffree) = nodes_x(doffree) + magamp*mode_V(doffree-1,modeind);
    nodes_new = [nodes_x, nodes_y];
    subplot(1,Nmode,modeind); 
    plot(nodes(:,1),nodes(:,2),'ko--',nodes_new(:,1),nodes_new(:,2),'ro-');
    xlim([-3 3]);
    title(strcat('Mode shape - ',num2str(modeind)));
end
%%
save('ThreeStory-MCK.mat','Mfree','Kfree','Cfree','M','K','doffree','dofspec');

save('ThreeStory-geometry_info.mat','Nnodes','nodes','doffree');

%% Domain decomposition
Ns = 2; % number of subdomains

D = RayDamp(1)*M + RayDamp(2)*K;



Kb = blkdiag(0,[4.510 -2.533 0.432; -2.533 3.292 -1.395; 0.432 -1.395 0.960])*1e4*1e3; % experimental
Db = blkdiag(0,[676.5 -380 64.5; -380 493.8 -209.3; 64.5 -209.3 144])*1e3; % experimental
mean([Db(2,3)/Kb(2,3),Db(4,3)/Kb(4,3),Db(2,4)/Kb(2,4)])*Kb - Db
Mb = (Db - RayDamp(2)*Kb) / RayDamp(1); cb = -[1;1;1;1]; fb = 0; Set_load_B = [2,3,4]; doffreeB = [2,3,4]; dofspecB = 1;
NnodesB = Nnodes; nodesB = nodes;

Ma = M - Mb; Da = D - Db; Ka = K - Kb; ca = -[1;1;1;1]; fa = 0; Set_load_A = [2,3,4]; doffreeA = [2,3,4]; dofspecA = 1;
NnodesA = Nnodes; nodesA = nodes; 

Idoffree = [2,3,4]; Idofspec = 1; Inodes = nodes; W2SA = [1,2,3,4]; W2SB = [1,2,3,4]; S2WA = [1,2,3,4]; S2WB = [1,2,3,4];
f = 0;


[Vmode,Dmode] = eig(full(Ka(doffree,doffree)),full(Ma(doffree,doffree))); % K*V = M*V*D // V'*K*V = D // V'*M*V = I
[omegaA,w_order] = sort(sqrt(diag(Dmode))); mode_V = Vmode(:,w_order);
fprintf('Natural frequencies (OmegaA) are %4.3f, %3.2f, %3.2f Hz \n',omegaA(1:3)/2/pi)

[Vmode,Dmode] = eig(full(Kb(doffree,doffree)),full(Mb(doffree,doffree))); % K*V = M*V*D // V'*K*V = D // V'*M*V = I
[omegaB,w_order] = sort(sqrt(diag(Dmode))); mode_V = Vmode(:,w_order);
fprintf('Natural frequencies (OmegaB) are %4.3f, %3.2f, %3.2f Hz \n',omegaB(1:3)/2/pi)

save('ThreeStory-INP.mat', ...
    'Ma','Mb','Ka','Kb','Da','Db','ca','cb','fa','fb','Set_load_A','Set_load_B', ...
    'doffreeA','doffreeB','dofspecA','dofspecB','Idoffree','Idofspec','Inodes','W2SA','W2SB','S2WA','S2WB', ...
    'NnodesA','NnodesB','nodesA','nodesB', ...
    'M','K','D','f','doffree','dofspec','Nnodes','nodes')

