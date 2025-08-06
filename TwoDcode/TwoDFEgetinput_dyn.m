function [materials, Nnodes, Nel, nodes, elems, bcs, nodloads] = TwoDFEgetinput_dyn(inpfilename)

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
        end
    end
end

% Read the Mesh Data
fgetl(fid); % This reads the first (non-data) line
[mesh more] = fscanf(fid,'%d',2);
Nnodes = mesh(1);
Nel    = mesh(2);
nodes = zeros(Nnodes,2); % Initialize Total number of Nodes
elems = struct('typ', {}, 'matnum', {}, 'bxyz', {}, 'conn', {}, 'edgeloads', {});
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
        [bx more] = fscanf(fid,'%s',1);
        [by more] = fscanf(fid,'%s',1);
        elems(iel).bxyz = {str2func(bx) str2func(by)};
        if eltype == 'T3'
            [elem more] = fscanf(fid,'%d',3);
        elseif eltype == 'T6'
            [elem more] = fscanf(fid,'%d',6);
        elseif eltype == 'Q4'
            [elem more] = fscanf(fid,'%d',4);
        elseif eltype == 'Q8'
            [elem more] = fscanf(fid,'%d',8);
        elseif eltype == 'Q9'
            [elem more] = fscanf(fid,'%d',9);
        end
        elems(iel).conn = elem';
        elems(iel).edgeloads = [];
    end
end

% Read the Displacement & Velocity Boundary Conditions
fgetl(fid);
bcs.bcs = [];
bcs.disfunc = [];
bcs.velfunc = [];
more = true;
while more
    [bc more] = fscanf(fid,'%f',3);
    if isempty(bc); break; end
    [bcfuncxdis more] = fscanf(fid,'%s',1);
    [bcfuncydis more] = fscanf(fid,'%s',1);
    [bcfuncxvel more] = fscanf(fid,'%s',1);
    [bcfuncyvel more] = fscanf(fid,'%s',1);
    bcs.bcs = [bcs.bcs; bc'];
    bcs.disfunc = [bcs.disfunc; {str2func(bcfuncxdis) str2func(bcfuncydis)}];
    bcs.velfunc = [bcs.velfunc; {str2func(bcfuncxvel) str2func(bcfuncyvel)}];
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
        elems(iel).edgeloads.edge(numedgeloads+1,1) = edgenum;
        [tNx more] = fscanf(fid,'%s',1);
        [tNy more] = fscanf(fid,'%s',1);
        elems(iel).edgeloads.func(numedgeloads+1,1:2) = {str2func(tNx) str2func(tNy)};
    end
end

% Read the Nodal Loads
fgetl(fid);
nodloads.node = [];
nodloads.func = [];
more = true;
while more
    [load more] = fscanf(fid,'%f',1);
    if more        
        [loadx more] = fscanf(fid,'%s',1);
        [loady more] = fscanf(fid,'%s',1);
        nodloads.node = [nodloads.node; load'];
        nodloads.func = [nodloads.func; {str2func(loadx) str2func(loady)}];
    end
end

fclose(fid); % Close the file
