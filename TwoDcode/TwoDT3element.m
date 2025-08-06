function [Mel, Kel, fel, maxw] = TwoDT3element(nodexyz, Dmat, bxy, edgeloads, rho, M_chos)

% This subroutine calculates the "element" K and f vectors 
% Input:
% ------
% nodexyz : 3x2 matrix : [ x1 y1;
%                          x2 y2;
%                          x3 y3 ]
% Dmat : 3x3 matrix : Material "Dmat" given 
% bxy : 2x1 vector : [ bx;      CONSTANT "body force" for the element
%                      by ]
% edgeloads : ()x3 matrix :     CONSTANT "edge traction" on an edge
%             [ EdgeNumber, tnX, tnY;   (Upto 3 edges - or NO (ZERO) edges)
%               EdgeNumber, tnX, tnY; 
%               EdgeNumber, tnX, tnY; ] 
% ( Edge1:Node1-Node2, Edge2:Node2-Node3, Edge3:Node3-Node1 )
% M_chos: 0 - lumped mass / 1 - consistent mass (default)
if nargin < 6; M_chos = 1; end

Mel = zeros(6,6);
Kel = zeros(6,6);
fel = zeros(6,1);

x1 = nodexyz(1,1); y1 = nodexyz(1,2);
x2 = nodexyz(2,1); y2 = nodexyz(2,2);
x3 = nodexyz(3,1); y3 = nodexyz(3,2);

Area = 1/2*det([1 1 1 ; nodexyz']);
% AbsArea = Area;
AbsArea = abs(Area);

A1 = x2*y3 - x3*y2;    B1 = y2 - y3;    C1 = x3 -x2;
A2 = x3*y1 - x1*y3;    B2 = y3 - y1;    C2 = x1 -x3;
A3 = x1*y2 - x2*y1;    B3 = y1 - y2;    C3 = x2 -x1;

Bmat = 1/(2*Area) * ...
    [ B1  0   B2  0   B3  0 ;
       0 C1    0 C2    0 C3 ;
      C1 B1   C2 B2   C3 B3 ];      
Mel = rho*AbsArea/12* ...
    [2     0     1     0     1     0;
     0     2     0     1     0     1;
     1     0     2     0     1     0;
     0     1     0     2     0     1;
     1     0     1     0     2     0;
     0     1     0     1     0     2];
Mel = (1-M_chos)*diag(sum(Mel)) + M_chos*Mel;
Kel = AbsArea * (Bmat')*Dmat*Bmat;  

fel = AbsArea/3*[ bxy ; bxy ; bxy ];
numedgeloads = size(edgeloads,1);
for ii = 1:numedgeloads
    edgenum = edgeloads(ii,1);
    txy = edgeloads(ii,2:3)';
    edgenode1 = edgenum;
    edgenode2 = mod(edgenum,3)+1; % Edge1:1-2, Edge2:2-3, Edge3:3-1
    edgedofs = [2*edgenode1-1 2*edgenode1 2*edgenode2-1 2*edgenode2];
    edgelength = sqrt( (nodexyz(edgenode2,1)-nodexyz(edgenode1,1))^2 ...
                    +  (nodexyz(edgenode2,2)-nodexyz(edgenode1,2))^2 );
    fel(edgedofs) = fel(edgedofs) + edgelength/2*[ txy ; txy ];
end

% Maximum natural frequency
[~,D] = eig(Kel,Mel); maxw = max(sqrt(diag(D)));

