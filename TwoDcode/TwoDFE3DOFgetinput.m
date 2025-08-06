function [materials, Nnodes, Nel, nodes, elems, bcs, nodloads] = TwoDFE3DOFgetinput(inpfilename)
% 3 dof at each node

% Read the input file
fid = fopen(inpfilename,'r');

% Read the Material Data
fgetl(fid); % This reads the first (non-data) line
materials = [];
more = true;
while more
    [matnum more] = fscanf(fid,'%d',1);
    if more
        [mattyp more] = fscanf(fid,'%s',1);
        if matches(mattyp,'PlaneStress')
            materials(matnum).typ = mattyp;
            [rho more] = fscanf(fid,'%f',1);
            materials(matnum).rho = rho;
            [E more] = fscanf(fid,'%f',1);
            materials(matnum).E = E;
            [nu more] = fscanf(fid,'%f',1);
            materials(matnum).nu = nu;
        elseif matches(mattyp,'PlaneStrain')
            materials(matnum).typ = mattyp;
            [rho more] = fscanf(fid,'%f',1);
            materials(matnum).rho = rho;
            [E more] = fscanf(fid,'%f',1);
            materials(matnum).E = E;
            [nu more] = fscanf(fid,'%f',1);
            materials(matnum).nu = nu;
        elseif matches(mattyp,'Isotropic')
            materials(matnum).typ = mattyp;
            [rho more] = fscanf(fid,'%f',1);
            materials(matnum).rho = rho;
            [E more] = fscanf(fid,'%f',1);
            materials(matnum).E = E;
            [nu more] = fscanf(fid,'%f',1);
            materials(matnum).nu = nu;
        elseif matches(mattyp,'NeoHookean')
            materials(matnum).typ = mattyp;
            [rho more] = fscanf(fid,'%f',1);
            materials(matnum).rho = rho;
            [E more] = fscanf(fid,'%f',1);
            materials(matnum).E = E;
            [nu more] = fscanf(fid,'%f',1);
            materials(matnum).nu = nu;
        elseif matches(mattyp,'EulerBeam')
            materials(matnum).typ = mattyp;
            [rho more] = fscanf(fid,'%f',1);
            materials(matnum).rho = rho;
            [E more] = fscanf(fid,'%f',1);
            materials(matnum).E = E;
            [I more] = fscanf(fid,'%f',1);
            materials(matnum).I = I;
            [A more] = fscanf(fid,'%f',1);
            materials(matnum).A = A;
            
            [ytop more] = fscanf(fid,'%f',1);
            materials(matnum).ytop = ytop;
            [ybot more] = fscanf(fid,'%f',1);
            materials(matnum).ybot = ybot;
            [Qcen more] = fscanf(fid,'%f',1);
            materials(matnum).Qcen = Qcen;
            [b more] = fscanf(fid,'%f',1);
            materials(matnum).b = b;
        end
    end
end

% Read the Mesh Data
fgetl(fid); % This reads the first (non-data) line
[mesh more] = fscanf(fid,'%d',2);
Nnodes = mesh(1);
Nel    = mesh(2);
nodes = zeros(Nnodes,2); % Initialize Total number of Nodes
elems = struct('typ', {}, 'matnum', {}, 'bxy', {}, 'conn', {}, 'edgeloads', {});
elems(Nel).conn = []; % Initialize Total number of Elements
fgetl(fid); 

% Read the Nodes
fgetl(fid); % This reads the first (non-data) line
for inod = 1:Nnodes
    [xyzcoor more] = fscanf(fid,'%f',2);
    nodes(inod,:) = xyzcoor';
end
fgetl(fid); 

% nodes = [];
% more = true;
% while more
%     [xyzcoor more] = fscanf(fid,'%f',2);
%     nodes = [nodes; xyzcoor'];
% end

% Read the Elements - connectivity
fgetl(fid);
elems = [];
more = true;
while more
    [iel more] = fscanf(fid,'%d',1);
    if more
        [eltype more] = fscanf(fid,'%s',1);
        elems(iel).typ = eltype;
        [matnum more] = fscanf(fid,'%d',1);
        elems(iel).matnum = matnum;
        if strcmp(eltype,'T3')
            [bxy more] = fscanf(fid,'%f',2);
            [elem more] = fscanf(fid,'%d',3);
        elseif strcmp(eltype,'T6')
            [bxy more] = fscanf(fid,'%f',2);
            [elem more] = fscanf(fid,'%d',6);
        elseif strcmp(eltype,'Q4')
            [bxy more] = fscanf(fid,'%f',2);
            [elem more] = fscanf(fid,'%d',4);
        elseif strcmp(eltype,'Q8')
            [bxy more] = fscanf(fid,'%f',2);
            [elem more] = fscanf(fid,'%d',8);
        elseif strcmp(eltype,'Q9')
            [bxy more] = fscanf(fid,'%f',2);
            [elem more] = fscanf(fid,'%d',9);
        elseif strcmp(eltype,'B3') || strcmp(eltype,'B3FP')
            [bxy more] = fscanf(fid,'%f',3);
            [elem more] = fscanf(fid,'%d',2);
        end
        elems(iel).bxy = bxy;
        elems(iel).conn = elem';
        elems(iel).edgeloads = [];
    end
end

% Read the Displacement Boundary Conditions
fgetl(fid);
bcs = [];
more = true;
while more
    [bc more] = fscanf(fid,'%f',7);
    bcs = [bcs; bc'];
end

% Read the Edge Loads
fgetl(fid);
edgeloads = [];
more = true;
while more
    [iel more] = fscanf(fid,'%d',1);
    if more
        numedgeloads = size(elems(iel).edgeloads,1); % Current number of edge loads
        [edgenum more] = fscanf(fid,'%d',1);
        elems(iel).edgeloads(numedgeloads+1,1) = edgenum;
        [tN more] = fscanf(fid,'%f',2);
        elems(iel).edgeloads(numedgeloads+1,2:3) = tN';
    end
end

% Read the Nodal Loads
fgetl(fid);
nodloads = [];
more = true;
while more
    [load more] = fscanf(fid,'%f',4);
    nodloads = [nodloads; load'];
end

fclose(fid); % Close the file
