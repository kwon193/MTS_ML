function [strKirchhoff, Cijkl] = Isotropic(E, nu, F)
% For isotropic
% Input:
%        E: Elastic modulus
%        nu: Poisson's ratio
%        F: deformation gradient (=dx/dX, x: current, X: reference)
% Output:
%        strKirchhoff: Kirchhoff stress
%        Cijkl      : tangent stiffness

% Lame constants
lambda = E*nu/((1+nu)*(1-2*nu)); mu = E/(2*(1+nu));

C = F'*F; % right Cauchy-Green strain tensor
B = C'; % left Cauchy-Green strain tensor
E = 0.5*(C-eye(3)); % Green-Lagrange strain tensor

BTB = B'*B;
B2  = B*B;
trE = trace(E);

dl = eye(3); % Kronecker Delta
Cijkl = zeros(3,3,3,3); % tagent stiffness 
for i=1:3
    for j=1:3
        for k=1:3
            for l=1:3
                Cijkl(i,j,k,l) = lambda*B(i,j)*B(k,l) + (lambda*trE-mu)*(dl(j,k)*B(i,l)+dl(i,k)*B(j,l)) ...
                                 + mu*(dl(i,k)*BTB(j,l)+B(k,j)*B(i,l)+B(i,k)*B(j,l)+dl(j,k)*B2(i,l));
            end
        end
    end
end

strKirchhoff = (lambda*trE - mu)*B + mu*B2; % Kirchhoff

end
