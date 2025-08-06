function [strs,strsV,strs_top,strsV_top,strs_cen,strsV_cen,strs_bot,strsV_bot] = TwoDB3elempost(d, xy, E, I, ytop, ybot, Qcen, b)

% This subroutine calculates the "element" stress vectors
% Bar element + Bernoulli-Euler beam element
% Input:
% ------
% d  : 1x6 vector :      [dx1 dy1 dt1 dx2 dy2 dt2];
% xy : 2x2 matrix :      [ x1 y1;
%                          x2 y2]
% E, I, A: Material properties given (elastic modulus, second moment of inertia, cross-section area)

dx = xy(2,1)-xy(1,1); dy = xy(2,2)-xy(1,2);

L = sqrt(dx^2+dy^2); % length of frame
costh = dx/L; sinth = dy/L;
T = [costh, -sinth; % rotational matrix
     sinth, costh];
T3 = blkdiag(T,1,T,1);

dlocal = T3'*d';
strs_bar = E*(dlocal(4)-dlocal(1))/L;

% diffN = [-6/L^2+12*x/L^3, -4/L+6*x/L^2, 6/L^2-12*x/L^3, -2/L+6*x/L^2]
diffN_0 = [-6, -4*L, 6, -2*L]/L^2; % x = 0;
diffN_L = [6, 2*L, -6, 4*L]/L^2; % x = L;


V = E*I*[12/L^3, 6/L^2, -12/L^3, 6/L^2]*dlocal([2,3,5,6],1); % shear force

strs = zeros(2,3); % s11 - s22 - s12
strs(:,1) = strs_bar + ytop*E*[diffN_0; diffN_L]*dlocal([2,3,5,6],1); %% [s11 at node 1; s11 at node 2]
strs(:,3) = 0;
strs_top = [strs(:,1)*costh^2 + 2*strs(:,3)*sinth*costh, strs(:,1)*sinth^2 - 2*strs(:,3)*sinth*costh, -strs(:,1)*sinth*costh+strs(:,3)*(costh^2-sinth^2)];
strsV_top  = sqrt(strs(:,1).^2-strs(:,1).*strs(:,2)+strs(:,2).^2+3*strs(:,3).^2);	

strs(:,1) = [strs_bar; strs_bar];
strs(:,3) = V*Qcen/I/b;
strs_cen = [strs(:,1)*costh^2 + 2*strs(:,3)*sinth*costh, strs(:,1)*sinth^2 - 2*strs(:,3)*sinth*costh, -strs(:,1)*sinth*costh+strs(:,3)*(costh^2-sinth^2)];
strsV_cen  = sqrt(strs(:,1).^2-strs(:,1).*strs(:,2)+strs(:,2).^2+3*strs(:,3).^2);	

strs(:,1) = strs_bar + ybot*E*[diffN_0; diffN_L]*dlocal([2,3,5,6],1); %% [s11 at node 1; s11 at node 2]
strs(:,3) = 0;
strs_bot = [strs(:,1)*costh^2 + 2*strs(:,3)*sinth*costh, strs(:,1)*sinth^2 - 2*strs(:,3)*sinth*costh, -strs(:,1)*sinth*costh+strs(:,3)*(costh^2-sinth^2)];
strsV_bot  = sqrt(strs(:,1).^2-strs(:,1).*strs(:,2)+strs(:,2).^2+3*strs(:,3).^2);	

strsV_all = [strsV_top; strsV_cen; strsV_bot];
[strsV,maxind] = max(strsV_all);
if maxind == 1; strs = strs_top; elseif maxind == 2; strs = strs_cen; else; strs = strs_bot; end