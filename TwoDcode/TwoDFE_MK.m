% FE code for a 2D Problem

Generate_Mat_opt = 1; % 1 - adding compoenets / 0 - use sparse

% Read Input
[materials, Nnodes, Nel, nodes, elems, bcs, nodloads] = TwoDFEgetinput(strcat(pathname,inpfilename));

% Plot to check input
patchfaces = nan(Nel,9); % all element connectivities
for iel = 1:Nel
    elnodes = elems(iel).conn;
    if elems(iel).typ == 'T3'
        patchfaces(iel,1:length(elnodes)) = [elnodes(1) elnodes(2) ...
            elnodes(3) ] ;
    elseif elems(iel).typ == 'T6'
        patchfaces(iel,1:length(elnodes)) = [elnodes(1) elnodes(4) ...
            elnodes(2) elnodes(5) elnodes(3) elnodes(6) ] ;
    elseif elems(iel).typ == 'Q4'
        patchfaces(iel,1:length(elnodes)) = [elnodes(1) elnodes(2) ...
            elnodes(3) elnodes(4) ] ;
    elseif elems(iel).typ == 'Q8'
        patchfaces(iel,1:length(elnodes)) = [elnodes(1) elnodes(5) ...
            elnodes(2) elnodes(6) elnodes(3) elnodes(7) elnodes(4) ...
            elnodes(8) ] ;
    elseif elems(iel).typ == 'Q9'
        patchfaces(iel,1:length(elnodes)-1) = [elnodes(1) elnodes(5) ...
            elnodes(2) elnodes(6) elnodes(3) elnodes(7) elnodes(4) ...
            elnodes(8) ] ;
    end
end
if CheckOpt==1
    scrsz = get(0,'ScreenSize'); figure('Position',scrsz);
    patch('Vertices',nodes,'Faces',patchfaces, ...
        'FaceVertexCData',zeros(Nnodes,1),'FaceColor','flat');
    axis equal;     hold on;
    % Plot Element numbers
    for iel = 1:Nel
        elnodes = elems(iel).conn;
        text(mean(nodes(elnodes,1)), mean(nodes(elnodes,2)),num2str(iel));
    end
    % Plot Node numbers
    for inod = 1:Nnodes
        text(nodes(inod,1), nodes(inod,2),num2str(inod));
    end
end

if CheckOpt==1
    inpcorrect = inputdlg({'Input OK?'},'Input Check Dialog Box',1,{'y'});
    if inpcorrect{1} ~= 'y'
        return;
    end
end

% Initialize the global mass & stiffness matrix and load vector
if Generate_Mat_opt
	M = sparse(2*Nnodes,2*Nnodes);
	K = sparse(2*Nnodes,2*Nnodes);
	f = sparse(2*Nnodes,1);
end

if ~exist('M_chos','var'); M_chos = 1; end
maxw = 0;
indx = 0; indxf = 0;
for iel = 1:Nel
    elnodes = elems(iel).conn;
    nodexyz = nodes(elnodes,:);
    elmatnum = elems(iel).matnum;
    [Dmat,rho] = TwoDFEgetDmat(materials, elmatnum);
    bxy = elems(iel).bxy;
    edgeloads = elems(iel).edgeloads;
    Nelnodes = length(elnodes);

    % Get the element mass & stiffness matrix for the current element
    if elems(iel).typ == 'T3'
        [Mel, Kel, fel, maxwel] = TwoDT3element(nodexyz, Dmat, bxy, edgeloads, rho, M_chos);
    elseif elems(iel).typ == 'T6'
%         [Mel, Kel, fel] = TwoDT6element(nodexyz, Dmat, bxy, edgeloads, rho);
        [Mel, Kel, fel, maxwel] = TwoDT6exactelem(nodexyz, Dmat, bxy, edgeloads, rho, M_chos);
    elseif elems(iel).typ == 'Q4'
        [Mel, Kel, fel, maxwel] = TwoDQ4element(nodexyz, Dmat, bxy, edgeloads, rho, M_chos);
    elseif elems(iel).typ == 'Q8'
        [Mel, Kel, fel, maxwel] = TwoDQ8element(nodexyz, Dmat, bxy, edgeloads, rho, M_chos);
    elseif elems(iel).typ == 'Q9'
        [Mel, Kel, fel, maxwel] = TwoDQ9element(nodexyz, Dmat, bxy, edgeloads, rho, M_chos);
    end

    % Assemble the element mass & stiffness matrix into the global mass & stiffness matrix M & K
	eldofs = [2*elnodes-1 ; 2*elnodes];
	eldofs = reshape(eldofs,1, size(eldofs,1)*size(eldofs,2));
	if Generate_Mat_opt
		M(eldofs,eldofs) = M(eldofs,eldofs) + Mel;
		K(eldofs,eldofs) = K(eldofs,eldofs) + Kel;
		f(eldofs) = f(eldofs) + fel;
    else
		ind(indx+(1:(2*Nelnodes)^2)) = kron(ones(2*Nelnodes,1),eldofs');
		jnd(indx+(1:(2*Nelnodes)^2)) = kron(eldofs',ones(2*Nelnodes,1));
		indf(indxf+(1:(2*Nelnodes))) = eldofs';
		
		Mund(indx+(1:(2*Nelnodes)^2)) = reshape(Mel,numel(Mel),1);
		Kund(indx+(1:(2*Nelnodes)^2)) = reshape(Kel,numel(Kel),1);
		fund(indxf+(1:(2*Nelnodes))) = fel;

		indx = indx + (2*Nelnodes)^2; indxf = indxf + (2*Nelnodes);
	end
	
    maxw = max(maxw, maxwel);
end
if ~Generate_Mat_opt
	M = sparse(ind,jnd,Mund,2*Nnodes,2*Nnodes);
	K = sparse(ind,jnd,Kund,2*Nnodes,2*Nnodes);
	f = sparse(indf,1,fund,2*Nnodes,1);
end
% Add any nodal loads
for inodloads = 1:size(nodloads,1)
    nodenum = nodloads(inodloads,1);
    f(2*nodenum-1) = f(2*nodenum-1) + nodloads(inodloads,2);
    f(2*nodenum)   = f(2*nodenum)   + nodloads(inodloads,3);
end

% Apply boundary conditions
d = zeros(2*Nnodes,1);
doffree = [1:2*Nnodes]'; % All dofs
dofspec = [];
for ibc = 1:size(bcs,1)
    nodenum = bcs(ibc,1);
    if bcs(ibc,2) == 1
        dofspec = [dofspec; 2*nodenum-1];
        d(2*nodenum-1) = bcs(ibc,4);
    end
    if bcs(ibc,3) == 1
        dofspec = [dofspec; 2*nodenum  ];
        d(2*nodenum)   = bcs(ibc,5);
    end
end
doffree(dofspec) = []; % Delete specified dofs from All dofs