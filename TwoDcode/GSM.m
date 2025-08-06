function [x,flag] = GSM(A,b,Tol,MaxIter)
% Gauss-Seidel Method
% Solution of x in Ax=b using Gauss Seidel Method
% flag : 0 - tolerance <= Tol / 1 - Need more iterations
n = length(b);
x = zeros(n,1);
flag = 1;
for iter = 1:MaxIter
    x0 = x;
    for i=1:n; x(i) = (-A(i,1:i-1)*x(1:i-1)-A(i,i+1:n)*x0(i+1:n)+b(i))/A(i,i); end
    if norm(x0-x) < Tol; flag = 0; break; end
end