function [Mel, Kel, fel, maxw] = TwoDT6exactelem(nodexyz, Dmat, bxy, edgeloads, rho, M_chos)

% This subroutine calculates the "element" K and f vectors 
% Input:
% ------
% nodexyz : 6x2 matrix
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

Mel = zeros(12,12);
Kel = zeros(12,12);
fel = zeros(12,1);

% Constants from the underlying T3 element
x1 = nodexyz(1,1); y1 = nodexyz(1,2);
x2 = nodexyz(2,1); y2 = nodexyz(2,2);
x3 = nodexyz(3,1); y3 = nodexyz(3,2);

Area = 1/2*det([1 1 1 ; x1 x2 x3 ; y1 y2 y3]);
AbsArea = abs(Area);

% A(1) = x2*y3 - x3*y2;    B(1) = y2 - y3;    C(1) = x3 -x2;
% A(2) = x3*y1 - x1*y3;    B(2) = y3 - y1;    C(2) = x1 -x3;
% A(3) = x1*y2 - x2*y1;    B(3) = y1 - y2;    C(3) = x2 -x1;

A1 = x2*y3 - x3*y2;    B1 = y2 - y3;    C1 = x3 -x2;
A2 = x3*y1 - x1*y3;    B2 = y3 - y1;    C2 = x1 -x3;
A3 = x1*y2 - x2*y1;    B3 = y1 - y2;    C3 = x2 -x1;

% T6 shape function coefficients
Na = zeros(6,9);  % (6 rows for 6 shape functions ; 9 columns for 9 terms)
% Na = ()*L1 + ()*L2 + ()*L3 + ()*L1^2 + ()*L2^2 + ()*L3^2 + ()*L1*L2 + ()*L2*L3 + ()*L3*L1
Na = [ -1   0   0   2   0   0   0   0   0   ; ...
        0  -1   0   0   2   0   0   0   0   ; ...
        0   0  -1   0   0   2   0   0   0   ; ...
        0   0   0   0   0   0   4   0   0   ; ...
        0   0   0   0   0   0   0   4   0   ; ...
        0   0   0   0   0   0   0   0   4   ];

% Coefficients of T6 shape function derivatives
dNadx = zeros(6,4);  % (6 rows for 6 shape functions ; 4 columns for 4 terms)
% dNadx = () + ()*L1 + ()*L2 + ()*L3
dNadx = [   -B1/(2*Area)    4*B1/(2*Area)   0               0               ; ...
            -B2/(2*Area)    0               4*B2/(2*Area)   0               ; ...
            -B3/(2*Area)    0               0               4*B3/(2*Area)   ; ...
            0               2*B2/Area       2*B1/Area       0               ; ...
            0               0               2*B3/Area       2*B2/Area       ; ...
            0               2*B3/Area       0               2*B1/Area       ];

dNady = zeros(6,4);  % (6 rows for 6 shape functions ; 4 columns for 4 terms)
% dNady = () + ()*L1 + ()*L2 + ()*L3
dNady = [   -C1/(2*Area)    4*C1/(2*Area)   0               0               ; ...
            -C2/(2*Area)    0               4*C2/(2*Area)   0               ; ...
            -C3/(2*Area)    0               0               4*C3/(2*Area)   ; ...
            0               2*C2/Area       2*C1/Area       0               ; ...
            0               0               2*C3/Area       2*C2/Area       ; ...
            0               2*C3/Area       0               2*C1/Area       ];

% Exact Integral of dNadxy*dNbdxy in terms of L1^I * L2^J * L3^K for IJK = [000, 100, 010, 001]'*[000, 100, 010, 001]
Int_dNadxy_dNbdxy = 2*AbsArea*[ 1/2  1/6  1/6  1/6  ; ...
                                1/6  1/12 1/24 1/24 ; ...
                                1/6  1/24 1/12 1/24 ; ...
                                1/6  1/24 1/24 1/12 ];
        
% Exact integrated terms of the Stiffness Matrix "Kab"
for aa = 1:6
    for bb = 1:6
        dNadx_dNbdx = sum(sum(([dNadx(aa,:)]'*[dNadx(bb,:)]).*Int_dNadxy_dNbdxy));
        dNadx_dNbdy = sum(sum(([dNadx(aa,:)]'*[dNady(bb,:)]).*Int_dNadxy_dNbdxy));
        dNady_dNbdx = sum(sum(([dNady(aa,:)]'*[dNadx(bb,:)]).*Int_dNadxy_dNbdxy));
        dNady_dNbdy = sum(sum(([dNady(aa,:)]'*[dNady(bb,:)]).*Int_dNadxy_dNbdxy));
        K11 = Dmat(1,1)*dNadx_dNbdx + Dmat(3,1)*dNady_dNbdx + Dmat(1,3)*dNadx_dNbdy + Dmat(3,3)*dNady_dNbdy; 
        K12 = Dmat(1,3)*dNadx_dNbdx + Dmat(3,3)*dNady_dNbdx + Dmat(1,2)*dNadx_dNbdy + Dmat(3,2)*dNady_dNbdy; 
        K21 = Dmat(3,1)*dNadx_dNbdx + Dmat(2,1)*dNady_dNbdx + Dmat(3,3)*dNadx_dNbdy + Dmat(2,3)*dNady_dNbdy; 
        K22 = Dmat(3,3)*dNadx_dNbdx + Dmat(2,3)*dNady_dNbdx + Dmat(3,2)*dNadx_dNbdy + Dmat(2,2)*dNady_dNbdy; 
        Kel(2*aa-1:2*aa,2*bb-1:2*bb) = Kel(2*aa-1:2*aa,2*bb-1:2*bb) + [K11 K12 ; K21 K22];
    end
end

Mel = rho*abs(Area)/180* ...
    [6     0    -1     0    -1     0     0     0    -4     0     0     0;
     0     6     0    -1     0    -1     0     0     0    -4     0     0;
    -1     0     6     0    -1     0     0     0     0     0    -4     0;
     0    -1     0     6     0    -1     0     0     0     0     0    -4;
    -1     0    -1     0     6     0    -4     0     0     0     0     0;
     0    -1     0    -1     0     6     0    -4     0     0     0     0;
     0     0     0     0    -4     0    32     0    16     0    16     0;
     0     0     0     0     0    -4     0    32     0    16     0    16;
    -4     0     0     0     0     0    16     0    32     0    16     0;
     0    -4     0     0     0     0     0    16     0    32     0    16;
     0     0    -4     0     0     0    16     0    16     0    32     0;
     0     0     0    -4     0     0     0    16     0    16     0    32];
Mel = (1-M_chos)*diag(sum(Mel)) + M_chos*Mel;

% For CONSTANT Body force, Fel contribution
% Exact Integral of Na in terms of L1^I * L2^J * L3^K for IJK = (100, 010, 001, 200, 020, 002, 110, 011, 101)
Int_Na = 2*AbsArea*[ 1/6  1/6  1/6  1/12 1/12 1/12 1/24 1/24 1/24 ];
fel(2*(1:6)-1) = (Na*Int_Na')*bxy(1,1);
fel(2*(1:6))   = (Na*Int_Na')*bxy(2,1);

% Exact Edge Integrals of Na in terms of L1^I * L2^J * L3^K for IJK = (100, 010, 001, 200, 020, 002, 110, 011, 101)
% 3 rows for 3 edges and 9 columns for the 9 terms of Na polynomials 
Edge_Int_Na(1,1:9) = [ 1/2  1/2  0    1/3  1/3  0    1/6  0    0   ];
Edge_Int_Na(2,1:9) = [ 0    1/2  1/2  0    1/3  1/3  0    1/6  0   ];
Edge_Int_Na(3,1:9) = [ 1/2  0    1/2  1/3  0    1/3  0    0    1/6 ]; 

% For CONSTANT edge loads,
numedgeloads = size(edgeloads,1);
for ii = 1:numedgeloads
    edgenum = edgeloads(ii,1);
    txy = edgeloads(ii,2:3)';
    edgenode1 = edgenum;
    edgenodmid = edgenum+3;
    edgenode2 = mod(edgenum,3)+1; % Edge1:1-2, Edge2:2-3, Edge3:3-1

    edgelength = sqrt( (nodexyz(edgenode2,1)-nodexyz(edgenode1,1))^2 ...
                    +  (nodexyz(edgenode2,2)-nodexyz(edgenode1,2))^2 );
                
    fel(2*(1:6)-1) = fel(2*(1:6)-1) + edgelength*(Na*[Edge_Int_Na(edgenum,:)]')*txy(1,1);
    fel(2*(1:6))   = fel(2*(1:6))   + edgelength*(Na*[Edge_Int_Na(edgenum,:)]')*txy(2,1);
end

% Maximum natural frequency
[~,D] = eig(Kel,Mel); maxw = max(sqrt(diag(D)));

