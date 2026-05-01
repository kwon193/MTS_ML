% FE2D code frame input file (*.txt)
% Beam: horizontal frame 
% Column: vertical frame
clear all; clc; close all; % clear all the existing variables (new start)

Nstory = 9; NBase = 1; Nbay = 5; 
NFVert = Nstory + NBase;
NFHori = Nbay;

% Dimensions
bayWidth = [30; 30; 30; 30; 30]; % ft
bayWidth = bayWidth*0.3048; % m
BaseHeight = [12]; % ft
BaseHeight = BaseHeight*0.3048; % m
StoryHeight = [18; 13; 13; 13; 13; 13; 13; 13; 13]; % ft
StoryHeight = StoryHeight*0.3048; % m
AllHeight = [BaseHeight; StoryHeight];
% Nxbay = [2; 3; 5; 2; 2]; Nystory = [2; 5; 3; 2; 3; 2; 2; 1; 4; 2];
Nxbay = [1; 1; 1; 1; 1]*10; Nystory = [1; 1; 1; 1; 1; 1; 1; 1; 1; 1]*10;
dxbay = bayWidth./Nxbay; dystory = AllHeight./Nystory;

cumbayWidth = cumsum(bayWidth);
cumBaseHeight = cumsum(BaseHeight);
cumStoryHeight = cumsum(StoryHeight);

% Generate nodes
x = [];
xstart = 0;
for ind = 1:NFHori
    xend = xstart + bayWidth(ind);
    if ind == 1
        x = [x, xstart:dxbay(ind):xend];
    else
        x = [x, xstart+dxbay(ind):dxbay(ind):xend];
    end
    xstart = xend;
end
y = [];
ystart = -sum(BaseHeight);
for ind = 1:NFVert
    yend = ystart + AllHeight(ind);
    if ind == 1
        y = [y, ystart:dystory(ind):yend];
    else
        y = [y, ystart+dystory(ind):dystory(ind):yend];
    end
    ystart = yend;
end

Nx = length(x); Ny = length(y);
nodes = [];
for ynd = 1:Ny
    for xnd = 1:Nx    
        nodes = [nodes; x(xnd) y(ynd)];
    end
end

% Connectivity matrix
elemsB3 = []; % moment resisting connectoin
temp = 1; tempp = 1; for ind = 1:NFHori; temp = temp + Nxbay(ind); tempp = [tempp temp]; end
for ynd = 1:Ny-1 % column component (vertical)
    for xnd = tempp
        elemsB3 = [elemsB3; (ynd-1)*Nx+[xnd xnd+Nx]];
    end
end
temp = 1; tempp = 1; for ind = 1:NFVert; temp = temp + Nystory(ind); tempp = [tempp temp]; end; tempp(1) = [];
for ynd = tempp % beam component (horizontal)
    for xnd = 1:Nx - 2
        elemsB3 = [elemsB3; (ynd-1)*Nx+[xnd xnd+1]];
    end
end
elemsB3FP = []; % simple (hinged) connection
for ynd = tempp % beam component (horizontal) at right edge
    for xnd = Nx - 1
        elemsB3FP = [elemsB3FP; (ynd-1)*Nx+[xnd xnd+1]];
    end
end

% Remove redundant nodes
RedundantNode = setdiff((1:size(nodes,1))',unique([elemsB3; elemsB3FP]));
nodes(RedundantNode,:) = [];
for ind = 1:size(elemsB3,1)
    for jnd = 1:size(elemsB3,2)
        comp = elemsB3(ind,jnd);
        elemsB3(ind,jnd) = comp - sum(RedundantNode<comp);
    end
end
for ind = 1:size(elemsB3FP,1)
    for jnd = 1:size(elemsB3FP,2)
        comp = elemsB3FP(ind,jnd);
        elemsB3FP(ind,jnd) = comp - sum(RedundantNode<comp);
    end
end

% checking componenets
figure; hold on;
for ind = 1:size(elemsB3,1)
    NodeSet = elemsB3(ind,1:end);
    xycoord = nodes(NodeSet,:);
    plot(xycoord(:,1),xycoord(:,2),'ko-');
end
for ind = 1:size(elemsB3FP,1)
    NodeSet = elemsB3FP(ind,1:end);
    xycoord = nodes(NodeSet,:);
    plot(xycoord(:,1),xycoord(:,2),'ro-');
end

%% Properties for wide flange baem
% W14x500; W14x455; W14x370; W14x283; W14x257; 
% W36x160; W36x135; W30x99; W27x84; W24x68
A_W = [147;134;109;83.3;75.6;47;39.7;29.1;24.8;20.1]; % in^2
I_W = [8210;7190;5440;3840;3400;9760;7800;3990;2850;1830]; % in^4
A_W = A_W/(39.3701)^2; % m^2
I_W = I_W/(39.3701)^4; % m^4
AI_W = [A_W, I_W];

h_W = [19.6; 19; 17.9; 16.7; 16.4; 36; 35.6; 29.7; 26.7; 23.7]/(39.3701); % Depth [m]
b_W = [17; 16.8; 16.5; 16.1; 16; 12; 12; 10.5; 10; 8.97]/(39.3701); % Width [m];
tf_W = [3.5; 3.21; 2.66; 2.07; 1.89; 1.02; 0.79; 0.67; 0.64; 0.585]/(39.3701); % flange thickness [m]
tw_W = [2.19; 2.02; 1.66; 1.29; 1.18; 0.65; 0.6; 0.52; 0.46; 0.415]/(39.3701); % web thickness [m] = effective b

hw_W = h_W - 2*tf_W;
y_W = [h_W/2 h_W/2]; % ytop, ybot
Q_W = b_W./8.*(h_W.^2-hw_W.^2) + tw_W./8.*hw_W.^2; % Qcen
AIyQb_W = [AI_W, y_W, Q_W, tw_W];

%% Write txt file (Matlab input)
% Properties
E_s = 2e11; % for steel
rho_s = 7850; % for steel
% Column
ratioCol = 1.83/3.96;
AIyQb_col = [AIyQb_W(1,:);
        AIyQb_W(1,:);
        ratioCol*AIyQb_W(1,:) + (1-ratioCol)*AIyQb_W(2,:);
        AIyQb_W(2,:);
        ratioCol*AIyQb_W(2,:) + (1-ratioCol)*AIyQb_W(3,:);
        AIyQb_W(3,:);
        ratioCol*AIyQb_W(3,:) + (1-ratioCol)*AIyQb_W(4,:);
        AIyQb_W(4,:);
        ratioCol*AIyQb_W(4,:) + (1-ratioCol)*AIyQb_W(5,:);
        AIyQb_W(5,:)];
AIyQbErho_col = [AIyQb_col, E_s*ones(size(AIyQb_col,1),1), rho_s*ones(size(AIyQb_col,1),1)];
% Beam
AIyQb_beam = [AIyQb_W(6,:);
           AIyQb_W(6,:);
           AIyQb_W(6,:);
           AIyQb_W(7,:);
           AIyQb_W(7,:);
           AIyQb_W(7,:);
           AIyQb_W(7,:);
           AIyQb_W(8,:);
           AIyQb_W(9,:);
           AIyQb_W(10,:)];
% SeismicMass = [9.65e5; 1.01e6; 9.89e5; 9.89e5; 9.89e5; 9.89e5; 9.89e5; 9.89e5; 9.89e5;1.07e6]; % kg
SeismicMass = [66;69;67.7;67.7;67.7;67.7;67.7;67.7;67.7;73.2]/2; % kips s^2/ft
SeismicMass = SeismicMass*4448.22*3.28084; % kg
% AIyQbErho_beam = [AIyQb_beam, E_s*ones(size(AIyQb_beam,1),1), rho_s*ones(size(AIyQb_beam,1),1)+SeismicMass./AIyQb_beam(:,1)/sum(bayWidth)];
AIyQbErho_beam = [AIyQb_beam, E_s*ones(size(AIyQb_beam,1),1), SeismicMass./AIyQb_beam(:,1)/sum(bayWidth)];
AIyQbErho = [AIyQbErho_col; AIyQbErho_beam];
E = AIyQbErho(:,7);
rho = AIyQbErho(:,8);
A = AIyQbErho(:,1);
I = AIyQbErho(:,2);
ytop = AIyQbErho(:,3);
ybot = AIyQbErho(:,4);
Qcen = AIyQbErho(:,5);
b = AIyQbErho(:,6);


fids = fopen(strcat('FE2dB3-Beam-INP.txt'),'w');
fprintf(fids,'MaterialData (MaterialNumber, Material, rho, E, I, A, ytop, ybot, Qcen, b) \n');
for ind = 1:length(rho)
    fprintf(fids,'\t %5d \t EulerBeam \t %e \t %e \t %e \t %e \t %e \t %e \t %e \t %e \n',ind,rho(ind),E(ind),I(ind),A(ind),ytop(ind),ybot(ind),Qcen(ind),b(ind));
end
fprintf(fids,'Mesh Parameters: (Total-number-of-Nodes Total-number-of-Elements) \n');
Nnodes = size(nodes,1); Nelms = size(elemsB3,1)+size(elemsB3FP,1);
fprintf(fids,'\t %5d \t %5d \n',Nnodes,Nelms);
fprintf(fids,'Nodal Coordinates (x,y) \n');
for ind = 1:Nnodes
    fprintf(fids,'\t %e \t %e \n', nodes(ind,1), nodes(ind,2));
end

fprintf(fids,'Element Connectivities (ElementNumber, Type, MaterialNumber, bx, by, btheta, Connectivity: (Node1, Node2, Node3 ... ))  \n');
for ind = 1:size(elemsB3,1)
    ct = ind;
    NodeSet = elemsB3(ind,1:end);
    bx = '0';
    by = '0';
    btheta = '0';
    xycoord = nodes(NodeSet,:);
    xc = mean(xycoord(:,1)); yc = mean(xycoord(:,2));
    if any(abs(xc - [0; cumbayWidth]) < 1e-7)
        if yc < 0
            MatN = 1;
        elseif yc < cumStoryHeight(1)
            MatN = 2;
        else
            MatN = find(yc-cumStoryHeight>0,1,'last') + 2;
        end
    end
    if any(abs(yc - [-cumBaseHeight; 0; cumStoryHeight]) < 1e-7)
        if yc < cumStoryHeight(1)
            MatN = 11;
        else
            MatN = find(abs(yc-cumStoryHeight)<1e-7) + 11;
        end
    end
    fprintf(fids,'\t %5d \t B3 \t %5d \t %s \t %s \t %s \t \t %5d \t %5d \n',ct,MatN,bx,by,btheta,NodeSet);
end
ctstart = ct;
for ind = 1:size(elemsB3FP,1)
    ct = ind+ctstart;
    NodeSet = elemsB3FP(ind,1:end);
    bx = '0';
    by = '0';
    btheta = '0';
    xycoord = nodes(NodeSet,:);
    xc = mean(xycoord(:,1)); yc = mean(xycoord(:,2));
    if any(abs(xc - [0; cumbayWidth]) < 1e-7)
        if yc < 0
            MatN = 1;
        elseif yc < cumStoryHeight(1)
            MatN = 2;
        else
            MatN = find(yc-cumStoryHeight>0,1,'last') + 2;
        end
    end
    if any(abs(yc - [-cumBaseHeight; 0; cumStoryHeight]) < 1e-7)
        if yc < cumStoryHeight(1)
            MatN = 11;
        else
            MatN = find(abs(yc-cumStoryHeight)<1e-7) + 11;
        end
    end
    fprintf(fids,'\t %5d \t B3FP \t %5d \t %s \t %s \t %s \t \t %5d \t %5d \n',ct,MatN,bx,by,btheta,NodeSet);
end

fprintf(fids,'Displacement BCs (node, xspec(0-free, 1-spec), yspec(0-free, 1-spec), thetaspec(0-free, 1-spec), xspecdis,yspecdis,thetaspecdis) \n');
% Fixed BCs
BCind_bot  = find(abs(nodes(:,2)+BaseHeight(1))<1e-7); % bottom
BCind_ground = find(abs(nodes(:,2))<1e-7); % ground level
BCind_left_ground = find(abs(nodes(:,1))<1e-7 & abs(nodes(:,2))<1e-7); % left at ground level
BCind_right_ground = find(abs(nodes(:,1)-sum(bayWidth))<1e-7 & abs(nodes(:,2))<1e-7); % right at ground level
% BCind       = unique([BCind_bot; BCind_left_ground; BCind_right_ground]);
for ind = BCind_bot' % pinned
    fprintf(fids,'\t %5d \t 1 \t 1 \t 0 \t 0 \t 0 \t 0 \n',ind);
end
for ind = BCind_ground' % roller
    fprintf(fids,'\t %5d \t 1 \t 0 \t 0 \t 0 \t 0 \t 0 \n',ind);
end
% for ind = BCind_right_ground' % roller
%     fprintf(fids,'\t %5d \t 1 \t 0 \t 0 \t 0 \t 0 \t 0 \n',ind);
% end
fprintf(fids,'Edge Tractions: (ElementNumber, EdgeNumber (Edge1:Node1-Node2, Edge2:Node2-Node3, ...), tnX, tnY \n');
fprintf(fids,'Nodal Loads (node, xload yload thetaload) \n');
fclose(fids);