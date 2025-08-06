function [Conel] = TwoDT3elementCon(nodexyz, OrderLambda, edgenumlambda)
% This subroutine calculates the "element" K and f vectors 
% Input:
% ------
% nodexyz : 3x2 matrix : [ x1 y1;
%                          x2 y2;
%                          x3 y3 ]
% OrderLambda: Type of Lagrange multipliers (lumped:0 / linear:1 / quad:2)
% edgenumlambda : EdgeNumber for Lagrange multipliers
% ( Edge1:Node1-Node2, Edge2:Node2-Node3, Edge3:Node3-Node1 )

edgenode1 = edgenumlambda;
edgenode2 = mod(edgenumlambda,3)+1; % Edge1:1-2, Edge2:2-3, Edge3:3-1
edgelength = sqrt( (nodexyz(edgenode2,1)-nodexyz(edgenode1,1))^2 ...
                +  (nodexyz(edgenode2,2)-nodexyz(edgenode1,2))^2 );
if OrderLambda == 1
    Conel = edgelength/6*[2 0 1 0;
                          0 2 0 1;
                          1 0 2 0;
                          0 1 0 2];
elseif OrderLambda == 2
    Conel = edgelength/6*[1 0 0 0;
                          0 1 0 0;
                          0 0 1 0;
                          0 0 0 1;
                          2 0 2 0;
                          0 2 0 2];
end