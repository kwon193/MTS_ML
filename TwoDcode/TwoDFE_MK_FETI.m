% FE code for a 2D Problem with multi-subdomains

Generate_Mat_opt = 1; % 1 - adding compoenets / 0 - use sparse

% Read Input
[materials, Nnodes, Nel, nodes, elems, bcs, nodloads] = TwoDFEgetinput(strcat(pathname,inpfilename));

% Partitioned Domain
for is = 1:Ns; S(is).nodes = zeros(0,2); S(is).Nel = 0; end
for iel = 1:Nel
    elnodes = elems(iel).conn; xybar = mean(nodes(elnodes,:));
    for is = 1:Ns
        temp = 1;
        for js = is+1:Ns; if ~isempty(I(S2I(is,js)).Func); if I(S2I(is,js)).Func(xybar(1),xybar(2)) > 0; temp = 0; end; end; end
        for js = 1:is-1; if ~isempty(I(S2I(js,is)).Func); if I(S2I(js,is)).Func(xybar(1),xybar(2)) <= 0; temp = 0; end; end; end
        if temp==1
            S(is).Nel = S(is).Nel + 1;
            S(is).elems(S(is).Nel).typ = elems(iel).typ;
            S(is).elems(S(is).Nel).matnum = elems(iel).matnum;
            S(is).elems(S(is).Nel).bxy = elems(iel).bxy;
            S(is).elems(S(is).Nel).conn = elnodes;
            S(is).elems(S(is).Nel).edgeloads = elems(iel).edgeloads;
        end
    end
end

% Renumbering nodes in each subdomains
for is = 1:Ns
    S(is).S2W = []; % Vector: Subdomains node ordering to Whole domain node ordering
    for iel = 1:S(is).Nel; S(is).S2W = [S(is).S2W; S(is).elems(iel).conn']; end
    S(is).S2W = unique(S(is).S2W);
    S(is).W2S = sparse(Nnodes,1);  % Vector: Whole domain node ordering to Subdomains node ordering
    for inod = 1:Nnodes; temp = find(S(is).S2W==inod); if isempty(temp); temp = 0; end; S(is).W2S(inod) = temp; end
end
for is = 1:Ns; for iel = 1:S(is).Nel % Renumbering nodes in each subdomains
    S(is).elems(iel).conn = S(is).W2S(S(is).elems(iel).conn)';
end; S(is).nodes = nodes(S(is).S2W,:); S(is).Nnodes = size(S(is).nodes,1); end

% Subdomain sets of each nodes
W2S = [S(1:Ns).W2S];
SubSetNodes = nan(Nnodes,Ns);
for inod = 1:Nnodes
    temp = find(W2S(inod,:)~=0);
    SubSetNodes(inod,1:length(temp)) = temp;
end
NSubSetNodes = sum(~isnan(SubSetNodes),2); % Number of subdomains

% Find overlapping nodes
for is = 1:Ns; for js = is+1:Ns
    I(S2I(is,js)).nodes = nodes(find(W2S(:,is)~=0 & W2S(:,js)~=0),:);
end; end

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

if CheckOpt==1; figure('Position',scrsz); ColorIndex = lines(2*Ns); end
for is = 1:Ns
    S(is).patchfaces = nan(S(is).Nel,9); % all element connectivities
    for iel = 1:S(is).Nel
        elnodes = S(is).elems(iel).conn;
        if S(is).elems(iel).typ == 'T3'
            S(is).patchfaces(iel,1:length(elnodes)) = [elnodes(1) elnodes(2) ...
                elnodes(3) ] ;
        elseif S(is).elems(iel).typ == 'T6'
            S(is).patchfaces(iel,1:length(elnodes)) = [elnodes(1) elnodes(4) ...
                elnodes(2) elnodes(5) elnodes(3) elnodes(6) ] ;
        elseif S(is).elems(iel).typ == 'Q4'
            S(is).patchfaces(iel,1:length(elnodes)) = [elnodes(1) elnodes(2) ...
                elnodes(3) elnodes(4) ] ;
        elseif S(is).elems(iel).typ == 'Q8'
            S(is).patchfaces(iel,1:length(elnodes)) = [elnodes(1) elnodes(5) ...
                elnodes(2) elnodes(6) elnodes(3) elnodes(7) elnodes(4) ...
                elnodes(8) ] ;
        elseif S(is).elems(iel).typ == 'Q9'
            S(is).patchfaces(iel,1:length(elnodes)-1) = [elnodes(1) elnodes(5) ...
                elnodes(2) elnodes(6) elnodes(3) elnodes(7) elnodes(4) ...
                elnodes(8) ] ;
        end
    end
    if CheckOpt==1
        patch('Vertices',S(is).nodes,'Faces',S(is).patchfaces, ...
            'FaceVertexCData',is*ones(S(is).Nnodes,1),'FaceColor','flat');
        axis equal;     hold on; alpha(0.3);
        % Plot Element numbers
        for iel = 1:S(is).Nel
            elnodes = S(is).elems(iel).conn;
            text(mean(S(is).nodes(elnodes,1)), mean(S(is).nodes(elnodes,2)),strcat('S',num2str(is),'.',num2str(iel)),'color',ColorIndex(is+Ns,:));
        end
        % Plot Node numbers
        for inod = 1:S(is).Nnodes
            text(S(is).nodes(inod,1), S(is).nodes(inod,2),strcat('S',num2str(is),'.',num2str(inod)),'color',ColorIndex(is,:));
        end
    end
end

if CheckOpt==1
    inpcorrect = inputdlg({'Input OK?'},'Input Check Dialog Box',1,{'y'});
    if inpcorrect{1} ~= 'y'
        return;
    end
end

%%%%% Connectivity Matrix %%%%%
% node numbering in whole domain
AllINode = [];
for is = 1:Ns; for js = is+1:Ns
    I(S2I(is,js)).NodeWhole = find(W2S(:,is)~=0 & W2S(:,js)~=0);
    if length(I(S2I(is,js)).NodeWhole)==1; I(S2I(is,js)).NodeWhole = []; end
    AllINode = [AllINode; I(S2I(is,js)).NodeWhole];
end; end
uniqeAllINode = unique(AllINode);
temp = uniqeAllINode(find(histc(AllINode,uniqeAllINode)>2)); % Find which nodes shared more than 2 subdomains
for ind = 1:length(temp); for iI = 1:Ns*(Ns-1)
    tempfind = find(I(iI).NodeWhole==temp(ind));
    if ~isempty(tempfind); I(iI).NodeWhole(tempfind) = []; break; end
end; end

if OrderLambda == 0 % (lumped)
    for is = 1:Ns; for js = is+1:Ns
        I(S2I(is,js)).Nlambda = 2*length(2*I(S2I(is,js)).NodeWhole);
        I(S2I(is,js)).doflambda = [1:I(S2I(is,js)).Nlambda]';
        I(S2I(is,js)).S(is).ConJ = W2S(I(S2I(is,js)).NodeWhole,is);
        I(S2I(is,js)).S(is).ConJ = [2*I(S2I(is,js)).S(is).ConJ-1; 2*I(S2I(is,js)).S(is).ConJ];
        I(S2I(is,js)).S(is).ConJ = unique(I(S2I(is,js)).S(is).ConJ);
        I(S2I(is,js)).S(js).ConJ = W2S(I(S2I(is,js)).NodeWhole,js);
        I(S2I(is,js)).S(js).ConJ = [2*I(S2I(is,js)).S(js).ConJ-1; 2*I(S2I(is,js)).S(js).ConJ];
        I(S2I(is,js)).S(js).ConJ = unique(I(S2I(is,js)).S(js).ConJ);
        I(S2I(is,js)).S(is).Con = sparse(I(S2I(is,js)).doflambda,I(S2I(is,js)).S(is).ConJ,ones(I(S2I(is,js)).Nlambda,1),I(S2I(is,js)).Nlambda,2*S(is).Nnodes);
        I(S2I(is,js)).S(js).Con = sparse(I(S2I(is,js)).doflambda,I(S2I(is,js)).S(js).ConJ,-ones(I(S2I(is,js)).Nlambda,1),I(S2I(is,js)).Nlambda,2*S(js).Nnodes);
    end; end
else
    for is = 1:Ns;  for js = is+1:Ns
        I(S2I(is,js)).S(is).NodeSub = S(is).W2S(I(1).NodeWhole); % node numbering in subdomains
        I(S2I(is,js)).S(js).NodeSub = S(js).W2S(I(1).NodeWhole);
        if OrderKinematic==1 && OrderLambda==2
            I(S2I(is,js)).Nlambda = 2*(2*length(2*I(S2I(is,js)).NodeWhole)-1);
        elseif OrderKinematic==2 && OrderLambda==1
            I(S2I(is,js)).Nlambda = 2*(length(2*I(S2I(is,js)).NodeWhole)+1)/2;
        else        
            I(S2I(is,js)).Nlambda = 2*length(2*I(S2I(is,js)).NodeWhole);        
        end    
    end; end
    for is = 1:Ns; for js = is+1:Ns
        if I(S2I(is,js)).Nlambda
            I(S2I(is,js)).S(is).Con = sparse(I(S2I(is,js)).Nlambda,2*S(is).Nnodes);
            for iel = 1:S(is).Nel
                elnodes = S(is).elems(iel).conn;
                edgenumlambda = 0; % initialize
                if elems(iel).typ == 'T3' | elems(iel).typ == 'T6'
                    for jnd = 1:3
                        ii = mod(jnd-1,3)+1; jj = mod(jnd,3)+1;
                        if ismember(elnodes(ii),I(S2I(is,js)).S(is).NodeSub) & ismember(elnodes(jj),I(S2I(is,js)).S(is).NodeSub)
                            edgenumlambda = jnd;
                            elnodesedge = [elnodes(ii), elnodes(jj)];
                            if OrderKinematic==2; elnodesedge = [elnodesedge, elnodes(jnd+3)]; end
                    end; end
                elseif elems(iel).typ == 'Q4' | elems(iel).typ == 'Q8' | elems(iel).typ == 'Q9'
                    for jnd = 1:4
                        ii = mod(jnd-1,4)+1; jj = mod(jnd,4)+1;
                        if ismember(elnodes(ii),I(S2I(is,js)).S(is).NodeSub) & ismember(elnodes(jj),I(S2I(is,js)).S(is).NodeSub)
                            edgenumlambda = jnd;
                            elnodesedge = [elnodes(ii), elnodes(jj)];
                            if OrderKinematic==2; elnodesedge = [elnodesedge, elnodes(jnd+4)]; end
                end; end; end
                if edgenumlambda
                    [elnodeslambda,col] = find(I(S2I(is,js)).S(is).NodeSub==elnodes);
                    if length(elnodeslambda)==3 && OrderLambda==1; elnodeslambda = (elnodeslambda+1)/2; elnodeslambda(end)=[]; end
                    if (elems(1).typ == 'T3' | elems(1).typ == 'T6') & edgenumlambda == 3; elnodeslambda = flip(elnodeslambda); end
                    if (elems(1).typ == 'Q4' | elems(1).typ == 'Q8' | elems(1).typ == 'Q9') & edgenumlambda == 4; elnodeslambda = flip(elnodeslambda); end
                    if length(elnodeslambda)==2 && OrderLambda==2; elnodeslambda=[elnodeslambda;length(2*I(S2I(is,js)).NodeWhole)+min(elnodeslambda)]; end
                    nodexyz = S(is).nodes(elnodes,:);                    
                    % Get the connectivity matrix for the current element
                    if elems(iel).typ == 'T3'
                        [Conel] = TwoDT3elementCon(nodexyz, OrderLambda, edgenumlambda);
                    elseif elems(iel).typ == 'T6'
                        [Conel] = TwoDT6elementCon(nodexyz, OrderLambda, edgenumlambda);
                    elseif elems(iel).typ == 'Q4'
                        [Conel] = TwoDQ4elementCon(nodexyz, OrderLambda, edgenumlambda);
                    elseif elems(iel).typ == 'Q8'
                        [Conel] = TwoDQ8elementCon(nodexyz, OrderLambda, edgenumlambda);
                    elseif elems(iel).typ == 'Q9'
                        [Conel] = TwoDQ9elementCon(nodexyz, OrderLambda, edgenumlambda);
                    end                    
                    % Assemble the element connectivity matrix into the global connectivity matrix C
                    eldofs = [2*elnodesedge-1 ; 2*elnodesedge];
                    eldofs = reshape(eldofs,1, size(eldofs,1)*size(eldofs,2));            
                    eldofslambda = [2*elnodeslambda'-1 ; 2*elnodeslambda'];
                    eldofslambda = reshape(eldofslambda,1, size(eldofslambda,1)*size(eldofslambda,2));
                    I(S2I(is,js)).S(is).Con(eldofslambda,eldofs) = I(S2I(is,js)).S(is).Con(eldofslambda,eldofs) + Conel;
            end; end
            I(S2I(is,js)).S(js).Con = sparse(I(S2I(is,js)).Nlambda,2*S(js).Nnodes);
            for jel = 1:S(js).Nel
                elnodes = S(js).elems(jel).conn;
                edgenumlambda = 0; % initialize
                if elems(jel).typ == 'T3' | elems(jel).typ == 'T6'
                    for jnd = 1:3
                        ii = mod(jnd-1,3)+1; jj = mod(jnd,3)+1;
                        if ismember(elnodes(ii),I(S2I(is,js)).S(js).NodeSub) & ismember(elnodes(jj),I(S2I(is,js)).S(js).NodeSub)
                            edgenumlambda = jnd;
                            elnodesedge = [elnodes(ii), elnodes(jj)];
                            if OrderKinematic==2; elnodesedge = [elnodesedge, elnodes(jnd+3)]; end
                    end; end
                elseif elems(jel).typ == 'Q4' | elems(jel).typ == 'Q8' | elems(jel).typ == 'Q9'
                    for jnd = 1:4
                        ii = mod(jnd-1,4)+1; jj = mod(jnd,4)+1;
                        if ismember(elnodes(ii),I(S2I(is,js)).S(js).NodeSub) & ismember(elnodes(jj),I(S2I(is,js)).S(js).NodeSub)
                            edgenumlambda = jnd;
                            elnodesedge = [elnodes(ii), elnodes(jj)];
                            if OrderKinematic==2; elnodesedge = [elnodesedge, elnodes(jnd+4)]; end
                end; end; end
                if edgenumlambda
                    [elnodeslambda,col] = find(I(S2I(is,js)).S(js).NodeSub==elnodes);
                    if length(elnodeslambda)==3 && OrderLambda==1; elnodeslambda = (elnodeslambda+1)/2; elnodeslambda(end)=[]; end
                    if (elems(1).typ == 'T3' | elems(1).typ == 'T6') & edgenumlambda == 3; elnodeslambda = flip(elnodeslambda); end
                    if (elems(1).typ == 'Q4' | elems(1).typ == 'Q8' | elems(1).typ == 'Q9') & edgenumlambda == 4; elnodeslambda = flip(elnodeslambda); end
                    if length(elnodeslambda)==2 && OrderLambda==2; elnodeslambda=[elnodeslambda;length(2*I(S2I(is,js)).NodeWhole)+min(elnodeslambda)]; end
                    nodexyz = S(js).nodes(elnodes,:);                    
                    % Get the connectivity matrix for the current element
                    if elems(jel).typ == 'T3'
                        [Conel] = TwoDT3elementCon(nodexyz, OrderLambda, edgenumlambda);
                    elseif elems(jel).typ == 'T6'
                        [Conel] = TwoDT6elementCon(nodexyz, OrderLambda, edgenumlambda);
                    elseif elems(jel).typ == 'Q4'
                        [Conel] = TwoDQ4elementCon(nodexyz, OrderLambda, edgenumlambda);
                    elseif elems(jel).typ == 'Q8'
                        [Conel] = TwoDQ8elementCon(nodexyz, OrderLambda, edgenumlambda);
                    elseif elems(jel).typ == 'Q9'
                        [Conel] = TwoDQ9elementCon(nodexyz, OrderLambda, edgenumlambda);
                    end                    
                    % Assemble the element connectivity matrix into the global connectivity matrix C
                    eldofs = [2*elnodesedge-1 ; 2*elnodesedge];
                    eldofs = reshape(eldofs,1, size(eldofs,1)*size(eldofs,2));            
                    eldofslambda = [2*elnodeslambda'-1 ; 2*elnodeslambda'];
                    eldofslambda = reshape(eldofslambda,1, size(eldofslambda,1)*size(eldofslambda,2));
                    I(S2I(is,js)).S(js).Con(eldofslambda,eldofs) = I(S2I(is,js)).S(js).Con(eldofslambda,eldofs) + (-1)*Conel;
        end; end; end
    end; end
end

%%% Properties in each Subdomain
for is = 1:Ns    
    % Initialize the global mass & stiffness matrix and load vector
	if Generate_Mat_opt
		S(is).M = sparse(2*S(is).Nnodes,2*S(is).Nnodes);
		S(is).K = sparse(2*S(is).Nnodes,2*S(is).Nnodes);
		S(is).f = sparse(2*S(is).Nnodes,1);
	end
    if isfield(S,'M_chos'); M_chos = S(is).M_chos; else; M_chos = 1; end
    S(is).maxw = 0;
	indx = 0; indxf = 0;

    for iel = 1:S(is).Nel
        elnodes = full(S(is).elems(iel).conn);
        nodexyz = S(is).nodes(elnodes,:);
        elmatnum = S(is).elems(iel).matnum;
        [Dmat,rho] = TwoDFEgetDmat(materials, elmatnum);
        bxy = S(is).elems(iel).bxy;
        edgeloads = S(is).elems(iel).edgeloads;
        Nelnodes = length(elnodes);        

        % Get the element mass & stiffness matrix for the current element
        if S(is).elems(iel).typ == 'T3'
            [Mel, Kel, fel, maxwel] = TwoDT3element(nodexyz, Dmat, bxy, edgeloads, rho, M_chos);
        elseif S(is).elems(iel).typ == 'T6'
    %         [Mel, Kel, fel] = TwoDT6element(nodexyz, Dmat, bxy, edgeloads, rho);
            [Mel, Kel, fel, maxwel] = TwoDT6exactelem(nodexyz, Dmat, bxy, edgeloads, rho, M_chos);
        elseif S(is).elems(iel).typ == 'Q4'
            [Mel, Kel, fel, maxwel] = TwoDQ4element(nodexyz, Dmat, bxy, edgeloads, rho, M_chos);
        elseif S(is).elems(iel).typ == 'Q8'
            [Mel, Kel, fel, maxwel] = TwoDQ8element(nodexyz, Dmat, bxy, edgeloads, rho, M_chos);
        elseif S(is).elems(iel).typ == 'Q9'
            [Mel, Kel, fel, maxwel] = TwoDQ9element(nodexyz, Dmat, bxy, edgeloads, rho, M_chos);
        end
        
        % Assemble the element mass & stiffness matrix into the global mass & stiffness matrix M & K
		eldofs = [2*elnodes-1 ; 2*elnodes];
		eldofs = reshape(eldofs,1, size(eldofs,1)*size(eldofs,2));
		if Generate_Mat_opt			
			S(is).M(eldofs,eldofs) = S(is).M(eldofs,eldofs) + Mel;
			S(is).K(eldofs,eldofs) = S(is).K(eldofs,eldofs) + Kel;
			S(is).f(eldofs) = S(is).f(eldofs) + fel;
		else
			ind(indx+(1:(2*Nelnodes)^2)) = kron(ones(2*Nelnodes,1),eldofs');
			jnd(indx+(1:(2*Nelnodes)^2)) = kron(eldofs',ones(2*Nelnodes,1));
			indf(indxf+(1:(2*Nelnodes))) = eldofs';
			
			Mund(indx+(1:(2*Nelnodes)^2)) = reshape(Mel,numel(Mel),1);
			Kund(indx+(1:(2*Nelnodes)^2)) = reshape(Kel,numel(Kel),1);
			fund(indxf+(1:(2*Nelnodes))) = fel;

			indx = indx + (2*Nelnodes)^2; indxf = indxf + (2*Nelnodes);
		end

        S(is).maxw = max(S(is).maxw, maxwel);
    end
	if ~Generate_Mat_opt
		S(is).M = sparse(ind,jnd,Mund,2*S(is).Nnodes,2*S(is).Nnodes);
		S(is).K = sparse(ind,jnd,Kund,2*S(is).Nnodes,2*S(is).Nnodes);
		S(is).f = sparse(indf,1,fund,2*S(is).Nnodes,1);
		clear ind jnd indf Mund Kund fund
    end
	
    % Add any nodal loads
    if ~isempty(nodloads)
        S(is).nodloads = [S(is).W2S(nodloads(:,1)) nodloads(:,2:3)./NSubSetNodes(nodloads(:,1))];
        S(is).nodloads(find(S(is).nodloads(:,1)==0),:) = [];
    else; S(is).nodloads = []; end
    for inodloads = 1:size(S(is).nodloads,1)
        nodenum = S(is).nodloads(inodloads,1);
        S(is).f(2*nodenum-1) = S(is).f(2*nodenum-1) + S(is).nodloads(inodloads,2);
        S(is).f(2*nodenum)   = S(is).f(2*nodenum)   + S(is).nodloads(inodloads,3);
    end
    
    % Apply boundary conditions
    if ~isempty(bcs)
        S(is).bcs = [S(is).W2S(bcs(:,1)) bcs(:,2:5)]; % Subdomains
        S(is).bcs(find(S(is).bcs(:,1)==0),:) = [];
    else; S(is).bcs = []; end
    
    S(is).d = sparse(2*S(is).Nnodes,1);
    S(is).doffree = [1:2*S(is).Nnodes]'; % All dofs
    S(is).dofspec = [];
    for ibc = 1:size(S(is).bcs,1)
        nodenum = S(is).bcs(ibc,1);
        if S(is).bcs(ibc,2) == 1
            S(is).dofspec = [S(is).dofspec; 2*nodenum-1];
            S(is).d(2*nodenum-1) = S(is).bcs(ibc,4);
        end
        if S(is).bcs(ibc,3) == 1
            S(is).dofspec = [S(is).dofspec; 2*nodenum  ];
            S(is).d(2*nodenum)   = S(is).bcs(ibc,5);
        end
    end
    S(is).doffree(S(is).dofspec) = []; % Delete specified dofs from All dofs    
    for js = is+1:Ns  % Interfaces
        I(S2I(is,js)).bcs = zeros(0,5);
        for ind = 1:size(bcs,1); if ~isempty(find(I(S2I(is,js)).NodeWhole==bcs(ind,1)))
            I(S2I(is,js)).bcs = [I(S2I(is,js)).bcs; find(I(S2I(is,js)).NodeWhole==bcs(ind,1)) bcs(ind,2:5)];
        end; end
        I(S2I(is,js)).doffree = [1:I(S2I(is,js)).Nlambda]';
        I(S2I(is,js)).dofspec = [];
        for ibc = 1:size(I(S2I(is,js)).bcs,1)
            nodenum = I(S2I(is,js)).bcs(ibc,1);
            if I(S2I(is,js)).bcs(ibc,2) == 1
                I(S2I(is,js)).dofspec = [I(S2I(is,js)).dofspec; 2*nodenum-1];
            end
            if I(S2I(is,js)).bcs(ibc,3) == 1
                I(S2I(is,js)).dofspec = [I(S2I(is,js)).dofspec; 2*nodenum  ];
            end
        end
        I(S2I(is,js)).doffree(I(S2I(is,js)).dofspec) = []; % Delete specified dofs from All dofs    
    end
end