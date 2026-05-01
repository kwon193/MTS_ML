% Abaqus input file (*.inp) --->  FE2D code input file (*.txt)
clear all; clc; close all; % clear all the existing variables (new start)

% Obtain the input file name from the user & Read Input
inpfilename = uigetfile('*.inp','Select the input file'); 

RemoveFunc = @(x,y) logical(y<500+1e-7)&logical(x<1010+1e-7); % 0: remove / 1: preserve

%% Read inp file (Abaqus input)
fid = fopen(inpfilename,'r');
nset_ct = 0;
elset_ct = 0;
BeamSec_ct = 0;
Mat_ct = 0;
elemsB3 = [];
elemsBT = [];

while ~feof(fid)
    tline = fgetl(fid);
    % Read the Nodes
    if strcmp(tline,'*Node') 
        nodes = [];
        more = true;
        while more
            dummy = fscanf(fid,'%d',1);
            [xyzcoor more] = fscanf(fid,',%f,%f',2);
            nodes = [nodes; xyzcoor'];
        end
    end
    % Read the Elements - connectivity (B23)
    if strcmp(tline,'*Element, type=B23')         
        more = true;
        while more
            [elem more] = fscanf(fid,'%d,%d,%d',3);
            elemsB3 = [elemsB3; elem'];
        end
    end
    % Read the Elements - connectivity (B21)
    if strcmp(tline,'*Element, type=B21') 
        more = true;
        while more
            [elem more] = fscanf(fid,'%d,%d,%d',3);
            elemsBT = [elemsBT; elem'];
        end
    end
    % Read the Node sets
    if contains(tline,'*Nset, nset=') 
        stline = split(tline);
        nset_ct = nset_ct + 1;
        Nset(nset_ct).Name = stline{2}(6:end-1);
        nset = [];
        more = true;
        while more
            [node more] = fscanf(fid,'%d,',1);
            nset = [nset; node'];
        end
        [node more] = fscanf(fid,'%d',1);
        nset = [nset; node'];
        Nset(nset_ct).nset = nset;
    end
    % Read the Element sets
    if contains(tline,'*Elset, elset=') 
        stline = split(tline);
        elset_ct = elset_ct + 1;
        Elset(elset_ct).Name = stline{2}(7:end-1);
        if size(stline,1) > 3
            if strcmp(stline{4},'generate')
                [elem_generate] = fscanf(fid,'%d, %d, %d',3);
                elset = (elem_generate(1):elem_generate(3):elem_generate(2))';
            end
        else
            elset = [];
            more = true;
            while more
                [elem more] = fscanf(fid,'%d,',1);
                elset = [elset; elem'];
            end
            [elem more] = fscanf(fid,'%d',1);
            elset = [elset; elem'];
        end
        Elset(elset_ct).elset = elset;
    end
    % Read the Beam Section
    if contains(tline,'*Beam Section') 
        stline = split(tline);
        BeamSec_ct = BeamSec_ct + 1;
        BeamSec(BeamSec_ct).elsetName = stline{3}(7:end-1);
        BeamSec(BeamSec_ct).matName = stline{4}(10:end-1);
        BeamSec(BeamSec_ct).section = stline{6}(9:end);
        if strcmp(BeamSec(BeamSec_ct).section,'RECT')
            [infosection] = fscanf(fid,'%f, %f',2);
            [I,A,ytop,ybot,Qcen,be,As] = section_RECT(infosection(1),infosection(2));
        elseif strcmp(BeamSec(BeamSec_ct).section,'I')
            [infosection] = fscanf(fid,'%f, %f, %f, %f, %f, %f, %f',7);
            [I,A,ytop,ybot,Qcen,be,As] = section_I(infosection(2), infosection(3), infosection(5), infosection(7));
        end
        BeamSec(BeamSec_ct).I = I;
        BeamSec(BeamSec_ct).A = A;
        BeamSec(BeamSec_ct).ytop = ytop;
        BeamSec(BeamSec_ct).ybot = ybot;
        BeamSec(BeamSec_ct).Qcen = Qcen;
        BeamSec(BeamSec_ct).be = be;
        BeamSec(BeamSec_ct).As = As;
    end
    % Read the Materials
    if contains(tline,'*Material') 
        stline = split(tline);
        Mat_ct = Mat_ct + 1;
        Mat(Mat_ct).Name = stline{2}(6:end);
        tline = fgetl(fid);
        if strcmp(tline,'*Density') 
            [rho] = fscanf(fid,'%f,',1);
        end
        tline = fgetl(fid);
        tline = fgetl(fid);
        if strcmp(tline,'*Elastic') 
            [Enu] = fscanf(fid,'%f, %f',2);
        end
        Mat(Mat_ct).rho = rho;
        Mat(Mat_ct).E = Enu(1);
        Mat(Mat_ct).nu = Enu(2);
    end
end
fclose(fid); % Close the file

%% Remove nodes
nodes_rem = [];
for indrem = 1:size(nodes,1)
    if ~RemoveFunc(nodes(indrem,1),nodes(indrem,2))
        nodes_rem = [nodes_rem; indrem];
    end
end
index = (1:size(nodes,1))';
ct = 0;
for ind = 1:length(index)
    if ~ismember(index(ind),nodes_rem)
        ct = ct+1;
        index(ind) = ct;
    end
end
nodes(nodes_rem,:) = [];
elemsB3_rem = [];
for ind = 1:size(elemsB3,1)
    if any(ismember(elemsB3(ind,2:3),nodes_rem))
        elemsB3_rem = [elemsB3_rem; ind];
    end
end
elemsB3(elemsB3_rem,:) = [];
elemsB3(:,1) = (1:size(elemsB3,1))';
elemsB3(:,2:end) = index(elemsB3(:,2:end));
elemsBT_rem = [];
for ind = 1:size(elemsBT,1)
    if any(ismember(elemsBT(ind,2:3),nodes_rem))
        elemsBT_rem = [elemsBT_rem; ind];
    end
end
elemsBT(elemsBT_rem,:) = [];
elemsBT(:,1) = (1:size(elemsBT,1))';
elemsBT(:,2:end) = index(elemsBT(:,2:end));

nodes = [nodes(:,2) nodes(:,1)];

%% Renumbering
[nodes,index] = sortrows(nodes,1);
[nodes,index_] = sortrows(nodes,2);
index = index(index_);
for ind = 1:length(index); index2(ind,1) = find(index==ind); end
if ~isempty(elemsB3); elemsB3(:,2:3) = index2(elemsB3(:,2:3)); end
if ~isempty(elemsBT); elemsBT(:,2:3) = index2(elemsBT(:,2:3)); end
% if exist('Nset','var')
%     for ind = 1: length(Nset)
%         Nset(ind).nset = index2(Nset(ind).nset);
%     end
% end

%% Beam Section combined material properies & elset
for ind = 1:length(BeamSec)
    Matnum = find(strcmp(BeamSec(ind).matName,{Mat.Name}));
    BeamSec(ind).rho = Mat(Matnum).rho;
    BeamSec(ind).E = Mat(Matnum).E;
    BeamSec(ind).nu = Mat(Matnum).nu;
    Elsetnum = find(strcmp(BeamSec(ind).elsetName,{Elset.Name}));
    BeamSec(ind).elset = Elset(Elsetnum).elset;
    BeamSec(ind).G = BeamSec(ind).E./(2*(1+BeamSec(ind).nu));
end

%% Boundary of problem domain
xmin = min(nodes(:,1)); xmax = max(nodes(:,1));
ymin = min(nodes(:,2)); ymax = max(nodes(:,2));

%% Write txt file (Matlab input)
fids = fopen(strcat('FE2dB3-',inpfilename(1:end-4),'-remove-INP.txt'),'w');
fprintf(fids,'MaterialData (MaterialNumber, Material, rho, E, I, A, ytop, ybot, Qcen, b, G, As) \n');
for ind = 1:length(BeamSec)
    fprintf(fids,'\t %5d \t EulerBeam \t %e \t %e \t %e \t %e \t %e \t %e \t %e \t %e \t %e \t %e \n',ind,BeamSec(ind).rho,BeamSec(ind).E,BeamSec(ind).I,BeamSec(ind).A,BeamSec(ind).ytop,BeamSec(ind).ybot,BeamSec(ind).Qcen,BeamSec(ind).be, BeamSec(ind).G, BeamSec(ind).As);
end
fprintf(fids,'Mesh Parameters: (Total-number-of-Nodes Total-number-of-Elements) \n');
Nnodes = size(nodes,1); Nelms = size(elemsB3,1) + size(elemsBT,1);
fprintf(fids,'\t %5d \t %5d \n',Nnodes,Nelms);
fprintf(fids,'Nodal Coordinates (x,y) \n');
for ind = 1:Nnodes
    fprintf(fids,'\t %e \t %e \n', nodes(ind,1), nodes(ind,2));
end
fprintf(fids,'Element Connectivities (ElementNumber, Type, MaterialNumber, bx, by, btheta, Connectivity: (Node1, Node2, Node3 ... ))  \n');
ct = 0;
for ind = 1:size(elemsBT,1)
    ct = elemsBT(ind,1);
    MatN = [];
    for jnd = 1:length(BeamSec)
        if ismember(elemsBT(ind,1),BeamSec(jnd).elset)
            MatN = jnd;
        end
    end
    if isempty(MatN); error(strcat('elem',num2str(ct),' is not allocated in material types')); end
    NodeSet = elemsBT(ind,2:end);
    bx = '0';    by = '0';    btheta = '0'; % Assuming no body force
    fprintf(fids,'\t %5d \t BT \t %5d \t %s \t %s \t %s \t \t %5d \t %5d \n',ct,MatN,bx,by,btheta,NodeSet);
end
ct2 = ct;
for ind = 1:size(elemsB3,1)
    ct = elemsB3(ind,1);
    MatN = [];
    for jnd = 1:length(BeamSec)
        if ismember(elemsB3(ind,1),BeamSec(jnd).elset)
            MatN = jnd;
        end
    end
    if isempty(MatN); error(strcat('elem',num2str(ct),' is not allocated in material types')); end
    NodeSet = elemsB3(ind,2:end);
    bx = '0';    by = '0';    btheta = '0'; % Assuming no body force
    fprintf(fids,'\t %5d \t B3 \t %5d \t %s \t %s \t %s \t \t %5d \t %5d \n',ct+ct2,MatN,bx,by,btheta,NodeSet);
end
fprintf(fids,'Displacement BCs (node, xspec(0-free, 1-spec), yspec(0-free, 1-spec), thetaspec(0-free, 1-spec), xspecdis,yspecdis,thetaspecdis) \n');
% BCs
BCind_left  = find(abs(nodes(:,1)-xmin)<1e-7);
BCind_right = find(abs(nodes(:,1)-xmax)<1e-7);
BCind_bot   = find(abs(nodes(:,2)-ymin)<1e-7);
BCind_top   = find(abs(nodes(:,2)-ymax)<1e-7);

BCind_frame_center   = find(abs(nodes(:,2)-500)<1e-7);
BCind_frame_bottom   = find(abs(nodes(:,2)-200)<1e-7);
for ind = [BCind_bot'] % fixed
    % xspec = 1; yspec = 1; thetaspec = 0; % pinned
    xspec = 1; yspec = 1; thetaspec = 1; % fixed
    fprintf(fids,'\t %5d \t %d \t %d \t %d \t 0 \t 0 \t 0 \n',ind,xspec,yspec,thetaspec);
end
% for ind = [BCind_top']  % only consider for hori. direction
%     xspec = 0; yspec = 1; thetaspec = 1;
%     fprintf(fids,'\t %5d \t %d \t %d \t %d \t 0 \t 0 \t 0 \n',ind,xspec,yspec,thetaspec);
% end

fprintf(fids,'Edge Tractions: (ElementNumber, EdgeNumber (Edge1:Node1-Node2, Edge2:Node2-Node3, ...), tnX, tnY \n');
fprintf(fids,'Nodal Loads (node, xload yload thetaload) \n');
fclose(fids);

function [I,A,ytop,ybot,Qcen,be,As] = section_RECT(b,h)
    % Cross section: Rectangle 
    I = b*h^3/12; A = b*h; ytop = h/2; ybot = h/2;
    Qcen = b*h*h/4; % First moment of area at the center
    be = b; % effective width
    As = 5/6*A; % Timoshenko shear coefficient = 5/6
end

function [I,A,ytop,ybot,Qcen,be,As] = section_I(h_W, b_W, tf_W, tw_W)
    % Cross section: I-shape
    % h_W: Depth, b_W: Width, tf_W = flange thickness, tw_W = web thickness
    I = b_W.*h_W.^3/12 - (b_W-tw_W).*(h_W-2*tf_W).^3/12;
    % Iy = (h_W-2*tf_W).*tw_W.^3/12 + 2*tf_W.*b_W.^3/12;
    A = h_W.*b_W - (b_W-tw_W).*(h_W - 2*tf_W);
    ytop = h_W/2;
    ybot = h_W/2;
    hw_W = h_W - 2*tf_W;
    Qcen = b_W./8.*(h_W.^2-hw_W.^2) + tw_W./8.*hw_W.^2; % First moment of area at the center
    be = tw_W; % effective width
    As = 5/3*be.*tf_W;
end