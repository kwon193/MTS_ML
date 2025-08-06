function [Mel, Kel, fel] = TwoDT6element(nodexyz, Dmat, bxy, edgeloads, rho)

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

Mel = zeros(12,12);
Kel = zeros(12,12);
fel = zeros(12,1);

x1 = nodexyz(1,1); y1 = nodexyz(1,2);
x2 = nodexyz(2,1); y2 = nodexyz(2,2);
x3 = nodexyz(3,1); y3 = nodexyz(3,2);

Area = 1/2*det([1 1 1 ; x1 x2 x3 ; y1 y2 y3]);
AbsArea = abs(Area);

A(1) = x2*y3 - x3*y2;    B(1) = y2 - y3;    C(1) = x3 -x2;
A(2) = x3*y1 - x1*y3;    B(2) = y3 - y1;    C(2) = x1 -x3;
A(3) = x1*y2 - x2*y1;    B(3) = y1 - y2;    C(3) = x2 -x1;

% Using 3 TRIANGULAR Quadrature points (Reddy Pg-559 or Z&T Table 5.3)
L1 = [0.5 0.5 0];   
L2 = [0.5 0 0.5];   
L3 = [0 0.5 0.5];
L  = [ L1 ; ...
       L2 ; ...
       L3 ];
W  = [1/3 1/3 1/3 ];

for ig = 1:3 % The 3 Gauss points above
    % Construction of the Nmatrix and Bmatrix
    Nmat = zeros(2,12);
    Bmat = zeros(3,12);
    
    for ii = 1:3 % For N1, N2, N3
        Nmat(1, 2*ii-1) = (2*L(ii,ig)-1)*L(ii,ig);
        Nmat(2, 2*ii  ) = (2*L(ii,ig)-1)*L(ii,ig);

        Bmat(1, 2*ii-1) = (4*L(ii,ig)-1)*B(ii)/(2*Area);
        Bmat(2, 2*ii  ) = (4*L(ii,ig)-1)*C(ii)/(2*Area);
        Bmat(3, 2*ii-1) = (4*L(ii,ig)-1)*C(ii)/(2*Area);
        Bmat(3, 2*ii  ) = (4*L(ii,ig)-1)*B(ii)/(2*Area);
    end
    for ii = 4:6  % For N4, N5, N6
        n1 = ii-3; 
        n2 = mod(ii,3)+1;

        Nmat(1, 2*ii-1) = 4*L(n1,ig)*L(n2,ig);
        Nmat(2, 2*ii  ) = 4*L(n1,ig)*L(n2,ig);

        Bmat(1, 2*ii-1) = 2/Area*(L(n2,ig)*B(n1) + L(n1,ig)*B(n2));
        Bmat(2, 2*ii  ) = 2/Area*(L(n2,ig)*C(n1) + L(n1,ig)*C(n2));
        Bmat(3, 2*ii-1) = 2/Area*(L(n2,ig)*C(n1) + L(n1,ig)*C(n2));
        Bmat(3, 2*ii  ) = 2/Area*(L(n2,ig)*B(n1) + L(n1,ig)*B(n2));
    end

    % Now we have the Bmatrix at current Gauss point
    Mel = Mel + Nmat'*rho*Nmat * W(ig) * (abs(Area)); 
    Kel = Kel + Bmat'*Dmat*Bmat * W(ig) * (abs(Area)); 
    fel = fel + Nmat'*bxy * W(ig);
end

% For CONSTANT edge loads : the load will be distributed as 1/3 4/3 1/3
numedgeloads = size(edgeloads,1);
for ii = 1:numedgeloads
    edgenum = edgeloads(ii,1);
    txy = edgeloads(ii,2:3)';
    edgenode1 = edgenum;
    edgenodmid = edgenum+3;
    edgenode2 = mod(edgenum,3)+1; % Edge1:1-2, Edge2:2-3, Edge3:3-1
    edgedofs = [2*edgenode1-1  2*edgenode1 ...
                2*edgenodmid-1 2*edgenodmid ...
                2*edgenode2-1  2*edgenode2];

    edgelength = sqrt( (nodexyz(edgenode2,1)-nodexyz(edgenode1,1))^2 ...
                    +  (nodexyz(edgenode2,2)-nodexyz(edgenode1,2))^2 );
    fel(edgedofs) = fel(edgedofs) + edgelength/6*[ txy ; 4*txy; txy ];
end

