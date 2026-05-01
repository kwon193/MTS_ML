% FE code for a 2D Problem

% 2D structural mechanics EOM
% Small deformation 
% 06-14-2023 by S.B. Kwon
clear all; %clc; close all; % clear all the existing variables (new start)


% Check input
CheckOpt = 0; % 1: check / 0: no

% Obtain the input file name from the user
% [inpfilename,pathname] = uigetfile({'FE2d*.txt'},'Select the input file'); 
inpfilename = 'FE2dB3-Beam-INP.txt';
pathname = strcat(pwd,'/');

addpath('../../../../TwoDcode');

% Compute M and K matrices
TwoDFE3DOF_MK

% doffree componenets
Ndoffree = length(doffree);
Mfree = M(doffree,doffree);
Kfree = K(doffree,doffree);

% Damping
zeta1 = 0.02;    nCutOff = 10;
[V,D] = eig(full(Kfree),full(Mfree)); % K*V = M*V*D // V'*K*V = D // V'*M*V = I
[omega,w_order] = sort(sqrt(diag(D))); mode_V = V(:,w_order);
fprintf('First five natural frequencies are %4.3f, %3.2f, %3.2f, %3.2f, %3.2f Hz \n',omega(1:5)/2/pi)
fprintf('First ten natural frequencies are %4.3f, %3.2f, %3.2f, %3.2f, %3.2f, %3.2f, %3.2f, %3.2f, %3.2f, %3.2f Hz \n',omega(1:10)/2/pi)
% zeta = zeta1*(omega(1)*omega(nCutOff)+omega.^2)./(omega*omega(1)+omega*omega(nCutOff));
% C_bar = diag(2*zeta.*omega);
% C = Mfree*mode_V*C_bar*mode_V'*Mfree;
% Tr2_rigid = eye(Ndoffree); invTr2 = pinv(Tr2_rigid); invTr2t= pinv(Tr2_rigid');
% Cfree = invTr2t * C * invTr2;

RayDamp = [1, omega(1)^2; 1, omega(nCutOff)^2]\[2*zeta1*omega(1); 2*zeta1*omega(nCutOff)];
Cfree = Mfree*RayDamp(1) + Kfree*RayDamp(2);

%% checking mode shape
nodes_x = nodes(:,1); nodes_y = nodes(:,2);
x_order = find(mod(doffree,3)==1); y_order = find(mod(doffree,3)==2);
x_doffree = doffree(x_order); y_doffree = doffree(y_order);
scrsz = get(0,'ScreenSize'); figure('Position',scrsz);
magamp = 1000;
Nmode = 10;
for modeind = 1:Nmode
    nodes_x((x_doffree+2)/3) = nodes_x((x_doffree+2)/3) + magamp*mode_V(x_order,modeind);
    nodes_y((y_doffree+1)/3) = nodes_y((y_doffree+1)/3) + magamp*mode_V(y_order,modeind);
    nodes_new = [nodes_x, nodes_y];
    subplot(2,ceil(Nmode/2),modeind); 
    patch('Vertices',nodes,'Faces',patchfaces, ...
    'FaceVertexCData',zeros(Nnodes,1),'FaceColor','flat');
    axis equal;     hold on;
    patch('Vertices',nodes_new,'Faces',patchfaces, ...
    'FaceVertexCData',zeros(Nnodes,1),'FaceColor','flat','EdgeColor','r');
    axis equal;     hold on;
    title(strcat('Mode shape - ',num2str(modeind)));
    %{
    % Plot Element numbers
    for iel = 1:Nel
        elnodes = elems(iel).conn;
        text(mean(nodes(elnodes,1)), mean(nodes(elnodes,2)),num2str(iel));
    end
    % Plot Node numbers
    for inod = 1:Nnodes
        text(nodes(inod,1), nodes(inod,2),num2str(inod));
    end
    %}
end
%%
save('FE2dB3-NineStory-MCK.mat','Mfree','Kfree','Cfree','M','K','doffree','dofspec');

save('FE2dB3-NineStory-geometry_info.mat','Nnodes','nodes','doffree','Nel','patchfaces','elems','materials');

%% Domain decomposition
clear I
Ns = 2; % number of subdomains
I(1).Func = @(x,y) -(abs(x-22.86-y-5)/30+abs(x-22.86+y+5)/30-1); % -: subdomains 1 / +: subdomains 2
I(1).Func = @(x,y) -(abs(x-22.86-y-(4.2672-1e-3))/(27.432+1e-3)+abs(x-22.86+y+(4.2672-1e-3))/(27.432+1e-3)-1); % -: subdomains 1 / +: subdomains 2

% Matrix: Subdomains to Interface
S2I = zeros(Ns,Ns);
for is = 1:Ns; S2I(is,is+1:end) = (is-1)*Ns-(is-1)*is/2+(1:Ns-is); end

TwoDFE3DOF_MK_FETI


Ma = S(1).M; Ka = S(1).K;
Mb = S(2).M; Kb = S(2).K;
% Rayleigh damping 
Da = RayDamp(1)*Ma + RayDamp(2)*Ka;
Db = RayDamp(1)*Mb + RayDamp(2)*Kb;
D = RayDamp(1)*M + RayDamp(2)*K;
ca = I(1).S(1).Con; cb = I(1).S(2).Con;

fa = S(1).f; fb = S(2).f;

if isempty(find(fa)); Set_load_A = []; else Set_load_A = find(fa); end
if isempty(find(fb)); Set_load_B = []; else Set_load_B = find(fb); end

doffreeA = S(1).doffree; doffreeB = S(2).doffree;
dofspecA = S(1).dofspec; dofspecB = S(2).dofspec;
Idoffree = I(1).doffree; Idofspec = I(1).dofspec;
Inodes = I(1).nodes; W2SA = S(1).W2S; W2SB = S(2).W2S; S2WA = S(1).S2W; S2WB = S(2).S2W;
NnodesA = S(1).Nnodes; NnodesB = S(2).Nnodes; NelA = S(1).Nel; NelB = S(2).Nel;
elemsA = S(1).elems; elemsB = S(2).elems; nodesA = S(1).nodes; nodesB = S(2).nodes; patchfacesA = S(1).patchfaces; patchfacesB = S(2).patchfaces;



save(strcat(pathname,erase(inpfilename,'.txt'),'.mat'), ...
    'Ma','Mb','Ka','Kb','Da','Db','ca','cb','fa','fb','Set_load_A','Set_load_B', ...
    'doffreeA','doffreeB','dofspecA','dofspecB','Idoffree','Idofspec','Inodes','W2SA','W2SB','S2WA','S2WB', ...
    'NnodesA','NnodesB','NelA','NelB','elemsA','elemsB','nodesA','nodesB','patchfacesA','patchfacesB','materials', ...
    'M','K','D','f','doffree','dofspec','Nnodes','Nel','elems','nodes','patchfaces')

