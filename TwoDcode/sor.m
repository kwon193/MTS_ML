function [x,flag] = sor(A,b,Tol,MaxIter,omega)
% Successive overrelaxation
% Solution of x in Ax=b
% omega: relaxation parameter
% flag : 0 - tolerance <= Tol / 1 - Need more iterations
n = length(b);
x = zeros(n,1);
flag = 1;
for iter = 1:MaxIter
    x0 = x;
    for i=1:n; x(i) = (1-omega)*x0(i) + omega*(-A(i,1:i-1)*x(1:i-1)-A(i,i+1:n)*x0(i+1:n)+b(i))/A(i,i); end
    if norm(x0-x) < Tol; flag = 0; break; end
end