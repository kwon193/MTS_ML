function [Conel] = TwoDQ9elementCon(xy, OrderLambda, edgenumlambda)

% This subroutine calculates the "element" K and f vectors
% Input:
% ------
% xy : 4x2 matrix :      [ x1 y1;
%                          x2 y2;
%                          x3 y3;
%                          x4 y4 ]
% OrderLambda: Type of Lagrange multipliers (lumped:0 / linear:1 / quad:2)
% edgenumlambda : EdgeNumber for Lagrange multipliers
% ( Edge1:Node1-Node2, Edge2:Node2-Node3, Edge3:Node3-Node1 )

% Construct Gauss point locations and weights in 2D for "n1d" points in 1-D
n1d = 3; % 2: Full integration    ;    1: Reduced integration
[xi1 wi] = Gauss1d(n1d); 
xi2 = xi1;

switch(edgenumlambda)
    case 1
        Xi  =  xi1;
        Eta = -ones(1,n1d);
    case 2
        Xi  =  ones(1,n1d);
        Eta =  xi2;
    case 3
        Xi  = -xi1;
        Eta =  ones(1,n1d);
    case 4
        Xi  = -ones(1,n1d);
        Eta = -xi2;
end

[Nhat, dNhatdxi, dNhatdeta] = TwoDQ9shape(Xi, Eta);
if OrderLambda==1
    [Nhatlambda] = TwoDQ4shape(Xi, Eta);
    Conel = zeros(8,18);
elseif OrderLambda==2
    [Nhatlambda] = TwoDQ9shape(Xi, Eta);
    Conel = zeros(18,18);
end

for ig = 1:n1d % gauss points along each edge

    % Get the jacobian and the determinant at the current gauss point
    Jmat = zeros(2);
    for inod = 1:9
        Jmat(1,1) = Jmat(1,1) + dNhatdxi(inod,ig)*xy(inod,1);
        Jmat(1,2) = Jmat(1,2) + dNhatdeta(inod,ig)*xy(inod,1);
        Jmat(2,1) = Jmat(2,1) + dNhatdxi(inod,ig)*xy(inod,2);
        Jmat(2,2) = Jmat(2,2) + dNhatdeta(inod,ig)*xy(inod,2);
    end

    switch(edgenumlambda)
        case {1,3}
            Lfac = sqrt( (Jmat(1,1))^2 + (Jmat(2,1))^2 );
        case {2,4}
            Lfac = sqrt( (Jmat(1,2))^2 + (Jmat(2,2))^2 );
    end

    N_mat = zeros(2,18);
    for j = 1:9 % 8 nodes
        N_mat(1, 2*j-1) = Nhat(j,ig);
        N_mat(2, 2*j)   = Nhat(j,ig);
    end
    
    if OrderLambda==1
        N_matlambda = zeros(2,8);
        for j = 1:4 % 4 nodes
            N_matlambda(1, 2*j-1) = Nhatlambda(j,ig);
            N_matlambda(2, 2*j)   = Nhatlambda(j,ig);
        end
    elseif OrderLambda==2
        N_matlambda = zeros(2,18);
        for j = 1:9 % 9 nodes
            N_matlambda(1, 2*j-1) = Nhatlambda(j,ig);
            N_matlambda(2, 2*j)   = Nhatlambda(j,ig);
        end
    end

    % Element Connectivity Matrix
    Conel = Conel + wi(ig)*N_matlambda'*N_mat*Lfac;

end % gauss points

edgenode1 = edgenumlambda;
edgenode2 = mod(edgenumlambda,4)+1; % Edge1:1-2, Edge2:2-3, Edge3:3-4, Edge4:4-1
edgenode3 = edgenumlambda+4;        % Edge1:5, Edge2:6, Edge3:7, Edge4:8

if OrderLambda==1
    Conel = Conel([2*edgenode1-1,2*edgenode1,2*edgenode2-1,2*edgenode2],[2*edgenode1-1,2*edgenode1,2*edgenode2-1,2*edgenode2,2*edgenode3-1,2*edgenode3]);
elseif OrderLambda==2
    Conel = Conel([2*edgenode1-1,2*edgenode1,2*edgenode2-1,2*edgenode2,2*edgenode3-1,2*edgenode3],[2*edgenode1-1,2*edgenode1,2*edgenode2-1,2*edgenode2,2*edgenode3-1,2*edgenode3]);
end
    



