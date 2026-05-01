% FE code for a 3-dof Problem

% 10-28-2025 by S.B. Kwon
clear all; %clc; close all; % clear all the existing variables (new start)


% Check input
CheckOpt = 0; % 1: check / 0: no

% Input
m0 = 0; m1 = 1; m2 = 1; m3 = 1;
k1 = 10; k2 = 5; k3 = 1;

% Compute M and K matrices
M = diag([m0, m1,m2,m3]);
K = [k1, -k1, 0, 0;
    -k1, k1+k2 -k2     0;
    0, -k2 k2+k3 -k3;
    0, 0   -k3    k3];
f = zeros(4,1);
d = zeros(4,1);
doffree = [2;3;4];
dofspec = [1];
nodes = [0, 0; 0, 1; 0, 2; 0, 3];
Nnodes = size(nodes,1);
patchfaces = [1 2;
              2 3;
              3 4];

% doffree componenets
Ndoffree = length(doffree);
Mfree = M(doffree,doffree);
Kfree = K(doffree,doffree);

% Natural freq
[V,D] = eig(full(Kfree),full(Mfree)); % K*V = M*V*D // V'*K*V = D // V'*M*V = I
[omega,w_order] = sort(sqrt(diag(D))); mode_V = V(:,w_order);
fprintf('Natural frequencies are %3.2f, %3.2f, %3.2f Hz \n',omega(1:3)/2/pi)

% No damping
RayDamp = [0, 0];
Cfree = Mfree*RayDamp(1) + Kfree*RayDamp(2);

%% checking mode shape
scrsz = get(0,'ScreenSize'); figure('Position',scrsz);
magamp = 1;
Nmode = 3;
for modeind = 1:Nmode
    nodes_x = nodes(:,1); nodes_y = nodes(:,2);
    nodes_x(doffree) = nodes_x(doffree) + magamp*mode_V(:,modeind);
    nodes_new = [nodes_x, nodes_y];
    subplot(1,3,modeind); 
    patch('Vertices',nodes,'Faces',patchfaces, ...
    'FaceVertexCData',zeros(Nnodes,1),'FaceColor','flat');
    axis equal;     hold on;
    plot(nodes(doffree,1),nodes(doffree,2),'ko','MarkerSize',20,'Linestyle','none');    
    patch('Vertices',nodes_new,'Faces',patchfaces, ...
    'FaceVertexCData',zeros(Nnodes,1),'FaceColor','flat','EdgeColor','r');
    plot(nodes_new(doffree,1),nodes_new(doffree,2),'ro','MarkerSize',20,'Linestyle','none');
    title(strcat('Mode shape - ',num2str(modeind)));
end
%%
save('ThreeDOF-MCK.mat','Mfree','Kfree','Cfree','M','K','doffree','dofspec');

save('ThreeDOF-geometry_info.mat','Nnodes','nodes','doffree','patchfaces');

%% Domain decomposition
clear I
Ns = 3;

Mc = diag([0 m1/2]);    Mb = diag([m1/2 m2/2]); Ma = diag([m2/2 m3]);
Kc = k1*[1, -1; -1, 1]; Kb = k2*[1, -1; -1, 1]; Ka = k3*[1, -1; -1, 1];
ca = [0 1; 0 0]';       cb = [-1 0; 0 -1]';     cc = [0 0; 1 0]';
fc = [0;0];             fb = [0;0];             fa = [0;0];

% Rayleigh damping 
Da = RayDamp(1)*Ma + RayDamp(2)*Ka;
Db = RayDamp(1)*Mb + RayDamp(2)*Kb;
Dc = RayDamp(1)*Mc + RayDamp(2)*Kc;
Dfree = RayDamp(1)*Mfree + RayDamp(2)*Kfree;

if isempty(find(fa)); Set_load_A = []; else Set_load_A = find(fa); end
if isempty(find(fb)); Set_load_B = []; else Set_load_B = find(fb); end
if isempty(find(fc)); Set_load_C = []; else Set_load_C = find(fc); end

doffreeC = [2]; doffreeB = [1;2]; doffreeA = [1;2];
dofspecC = [1]; dofspecB = [];    dofspecA = [];
Idoffree = [1;2]; Idofspec = [];
Inodes = [2;3];
W2SC = sparse(Nnodes,1); W2SC([1,2])=[1,2];
W2SB = sparse(Nnodes,1); W2SB([2,3])=[1,2];
W2SA = sparse(Nnodes,1); W2SA([3,4])=[1,2];
S2WC = [1;2]; S2WB = [2;3]; S2WA = [3;4];
NnodesA = 2; NnodesB = 2; NnodesC = 2;
nodesA = nodes(S2WA,:); nodesB = nodes(S2WB,:); nodesC = nodes(S2WC,:);
patchfacesC = patchfaces(1,:); patchfacesB = patchfaces(2,:); patchfacesA = patchfaces(3,:);

save('ThreeDOF-MCK_sub.mat', ...
    'Ma','Mb','Mc','Ka','Kb','Kc','Da','Db','Dc','ca','cb','cc','fa','fb','fc','Set_load_A','Set_load_B','Set_load_C', ...
    'doffreeA','doffreeB','doffreeC','dofspecA','dofspecB','dofspecC','Idoffree','Idofspec','Inodes','W2SA','W2SB','W2SC','S2WA','S2WB','S2WC', ...
    'NnodesA','NnodesB','NnodesC','nodesA','nodesB','nodesC','patchfacesA','patchfacesB','patchfacesC', ...
    'Mfree','Kfree','Dfree','f','doffree','dofspec','Nnodes','nodes','patchfaces')


%% Natural freq
[V,D] = eig(full(Ka(doffreeA,doffreeA)),full(Ma(doffreeA,doffreeA))); % K*V = M*V*D // V'*K*V = D // V'*M*V = I
[omega,w_order] = sort(sqrt(diag(D))); mode_V = V(:,w_order);
fprintf('A: Natural frequencies are %3.2f %3.2f Hz \n',omega(1:2)/2/pi)
[V,D] = eig(full(Ka(doffreeB,doffreeB)),full(Mb(doffreeB,doffreeB))); % K*V = M*V*D // V'*K*V = D // V'*M*V = I
[omega,w_order] = sort(sqrt(diag(D))); mode_V = V(:,w_order);
fprintf('B: Natural frequencies are %3.2f %3.2f Hz \n',omega(1:2)/2/pi)
[V,D] = eig(full(Kc(doffreeC,doffreeC)),full(Mc(doffreeC,doffreeC))); % K*V = M*V*D // V'*K*V = D // V'*M*V = I
[omega,w_order] = sort(sqrt(diag(D))); mode_V = V(:,w_order);
fprintf('C: Natural frequencies are %3.2f Hz \n',omega(1)/2/pi)
