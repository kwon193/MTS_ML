function [strs] = TwoDT6elempost(d, nodexyz, Dmat)

x1 = nodexyz(1,1); y1 = nodexyz(1,2);
x2 = nodexyz(2,1); y2 = nodexyz(2,2);
x3 = nodexyz(3,1); y3 = nodexyz(3,2);

Area = 1/2*det([1 1 1 ; x1 x2 x3 ; y1 y2 y3]);

B(1) = y2 - y3;    C(1) = x3 -x2;
B(2) = y3 - y1;    C(2) = x1 -x3;
B(3) = y1 - y2;    C(3) = x2 -x1;

% Using the locations of the 6 nodes 
L = [1 0 0 0.5 0.0 0.5; ...  
	 0 1 0 0.5 0.5 0.0; ...   
	 0 0 1 0.0 0.5 0.5];

for ig = 1:6 % The 6 points above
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

    strs(ig,1:3) = Dmat*Bmat*d;
end


