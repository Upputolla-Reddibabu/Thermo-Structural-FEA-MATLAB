%% fem_thermostructural.m
%  Sequentially (staggered) coupled thermo-structural FEM analysis
%  4-noded isoparametric elements, 2x2 Gauss integration, plane stress.
%  Step 1 : steady heat conduction  ->  nodal temperatures T
%  Step 2 : equilibrium with thermal strain eps0 = alpha*(T-Tref)*[1 1 0]'
%           -> nodal displacements, then stresses.
%  Units  : mm, N, MPa, W, deg C.      Run generate_mesh.m first.
clear; clc; close all;

%% ------------------------------------------------------------------
%  1. READ INPUT FILE
%% ------------------------------------------------------------------
fid   = fopen('input_file.txt','r');
ttl   = fgetl(fid);                                  %#ok<NASGU>
c     = fscanf(fid,'%d',4);   nn = c(1); ne = c(2); ntbc = c(3); nmbc = c(4);
mp    = fscanf(fid,'%f',6);
E = mp(1); nu = mp(2); alpha = mp(3); k = mp(4); t = mp(5); Tref = mp(6);
nodes = fscanf(fid,'%f',[3 nn])';     coord = nodes(:,2:3);
elem  = fscanf(fid,'%d',[5 ne])';     conn  = elem(:,2:5);
tbc   = fscanf(fid,'%f',[2 ntbc])';
mbc   = fscanf(fid,'%f',[3 nmbc])';
fclose(fid);

fsrc = 0;                                  % internal heat source f(x,y) [W/mm^3]
D = E/(1-nu^2) * [1 nu 0; nu 1 0; 0 0 (1-nu)/2];   % plane-stress matrix

% 2x2 Gauss points, ordered like the element nodes (needed for extrapolation)
g  = 1/sqrt(3);
gp = [-g -g; g -g; g g; -g g];             % weights are all 1

%% ------------------------------------------------------------------
%  2. STEP 1 : HEAT CONDUCTION   K_T * T = F_T
%     weak form: int( k grad(w).grad(T) ) dA = int( w f ) dA   (q = 0 on top/bottom)
%     Ke = t*int( B_T' k B_T ) dA ,   fe = t*int( N' f ) dA
%% ------------------------------------------------------------------
K_T = sparse(nn,nn);  F_T = zeros(nn,1);
for e = 1:ne
    nd = conn(e,:);  xy = coord(nd,:);
    Ke = zeros(4);   fe = zeros(4,1);
    for q = 1:4
        [N,dNxi] = shape_q4(gp(q,1),gp(q,2));
        J    = dNxi*xy;                    % Jacobian (2x2)
        dNdx = J\dNxi;                     % [dN/dx; dN/dy]  (2x4)
        detJ = det(J);
        Ke = Ke + t*k*(dNdx'*dNdx)*detJ;
        fe = fe + t*fsrc*N'*detJ;
    end
    K_T(nd,nd) = K_T(nd,nd) + Ke;
    F_T(nd)    = F_T(nd) + fe;
end
T = zeros(nn,1);
fixT = tbc(:,1);   T(fixT) = tbc(:,2);
freeT = setdiff((1:nn)',fixT);
T(freeT) = K_T(freeT,freeT) \ (F_T(freeT) - K_T(freeT,fixT)*T(fixT));

%% ------------------------------------------------------------------
%  3. STEP 2 : EQUILIBRIUM   K_u * u = F_th
%     Ke = t*int( B' D B ) dA ,  fe_th = t*int( B' D eps0 ) dA
%     eps0 = alpha*(T_gp - Tref)*[1 1 0]'   (T_gp interpolated from Step 1)
%% ------------------------------------------------------------------
ndof = 2*nn;
K = sparse(ndof,ndof);  F = zeros(ndof,1);
for e = 1:ne
    nd = conn(e,:);  xy = coord(nd,:);  Te = T(nd);
    edof = reshape([2*nd-1; 2*nd],1,[]);
    Ke = zeros(8);  fe = zeros(8,1);
    for q = 1:4
        [N,dNxi] = shape_q4(gp(q,1),gp(q,2));
        J = dNxi*xy;  dNdx = J\dNxi;  detJ = det(J);
        B = zeros(3,8);
        B(1,1:2:8) = dNdx(1,:);   B(2,2:2:8) = dNdx(2,:);
        B(3,1:2:8) = dNdx(2,:);   B(3,2:2:8) = dNdx(1,:);
        eps0 = alpha*(N*Te - Tref)*[1;1;0];
        Ke = Ke + t*(B'*D*B)*detJ;
        fe = fe + t*(B'*D*eps0)*detJ;
    end
    K(edof,edof) = K(edof,edof) + Ke;
    F(edof)      = F(edof) + fe;
end
fixU  = 2*mbc(:,1) - 2 + mbc(:,2);         % global dof numbers
U = zeros(ndof,1);  U(fixU) = mbc(:,3);
freeU = setdiff((1:ndof)',fixU);
U(freeU) = K(freeU,freeU) \ (F(freeU) - K(freeU,fixU)*U(fixU));
ux = U(1:2:end);  uy = U(2:2:end);

%% ------------------------------------------------------------------
%  4. STRESS RECOVERY  sigma = D*(B*u - eps0) at Gauss points,
%     extrapolated to nodes and averaged over the elements sharing a node
%% ------------------------------------------------------------------
Ex = zeros(4);                              % Gauss-to-node extrapolation matrix
nat = [-1 -1; 1 -1; 1 1; -1 1];
for a = 1:4, Ex(a,:) = shape_q4(nat(a,1)/g, nat(a,2)/g); end
sig = zeros(nn,3);  cnt = zeros(nn,1);  vmGP = zeros(ne,4);   % von Mises at Gauss points
for e = 1:ne
    nd = conn(e,:);  xy = coord(nd,:);  Te = T(nd);
    edof = reshape([2*nd-1; 2*nd],1,[]);  ue = U(edof);
    sg = zeros(4,3);
    for q = 1:4
        [N,dNxi] = shape_q4(gp(q,1),gp(q,2));
        J = dNxi*xy;  dNdx = J\dNxi;
        B = zeros(3,8);
        B(1,1:2:8) = dNdx(1,:);   B(2,2:2:8) = dNdx(2,:);
        B(3,1:2:8) = dNdx(2,:);   B(3,2:2:8) = dNdx(1,:);
        eps0 = alpha*(N*Te - Tref)*[1;1;0];
        sg(q,:) = (D*(B*ue - eps0))';
        vmGP(e,q) = sqrt(sg(q,1)^2 - sg(q,1)*sg(q,2) + sg(q,2)^2 + 3*sg(q,3)^2);
    end
    sig(nd,:) = sig(nd,:) + Ex*sg;   cnt(nd) = cnt(nd) + 1;
end
sig = sig./cnt;
sx = sig(:,1); sy = sig(:,2); txy = sig(:,3);
vm = sqrt(sx.^2 - sx.*sy + sy.^2 + 3*txy.^2);

fprintf('Max / min T          : %8.3f / %8.3f C\n', max(T), min(T));
fprintf('Max |u|, max |v|     : %.4e / %.4e mm\n', max(abs(ux)), max(abs(uy)));
fprintf('sigma_x  min / max   : %9.2f / %9.2f MPa\n', min(sx), max(sx));
fprintf('sigma_y  min / max   : %9.2f / %9.2f MPa\n', min(sy), max(sy));
fprintf('tau_xy   min / max   : %9.2f / %9.2f MPa\n', min(txy), max(txy));
fprintf('von Mises max (nodal, extrapolated) : %9.2f MPa\n', max(vm));
fprintf('von Mises max (Gauss points)        : %9.2f MPa\n', max(vmGP(:)));

%% ------------------------------------------------------------------
%  5. POST-PROCESSING
%% ------------------------------------------------------------------
plotfield(coord,conn,T ,'Temperature distribution (^\circC)');
plotfield(coord,conn,sx,'\sigma_{xx} (MPa)');
plotfield(coord,conn,sy,'\sigma_{yy} (MPa)');
plotfield(coord,conn,txy,'\tau_{xy} (MPa)');
plotfield(coord,conn,vm,'von Mises stress (MPa)');

% deformed shape (magnified)
scale = 0.1*max(coord(:,1))/max(sqrt(ux.^2+uy.^2));
figure('Color','w');
patch('Faces',conn,'Vertices',coord,'FaceColor','none','EdgeColor',[.7 .7 .7]); hold on
patch('Faces',conn,'Vertices',coord+scale*[ux uy],'FaceColor','none','EdgeColor','b');
axis equal tight; title(sprintf('Deformed mesh (magnification %.0fx)',scale));
xlabel('x (mm)'); ylabel('y (mm)');

% temperature along mid-height compared with the exact solution T = 100(1-x/L)
Lx = max(coord(:,1));  Hy = max(coord(:,2));
[~,inear] = min(abs(coord(:,2)-Hy/2));  ymid = coord(inear,2);   % node row nearest H/2
mid = abs(coord(:,2)-ymid) < 1e-6;
[xs,ix] = sort(coord(mid,1));  Tm = T(mid);
figure('Color','w');
plot(xs,Tm(ix),'ro-',xs,100*(1-xs/Lx),'k--','LineWidth',1.2);
legend('FEM','Exact 1-D'); xlabel('x (mm)'); ylabel('T (^\circC)'); grid on
title(sprintf('Temperature along y = %.1f mm (mid-height)',ymid));

%% ------------------------------------------------------------------
%  LOCAL FUNCTIONS
%% ------------------------------------------------------------------
function [N,dNxi] = shape_q4(xi,eta)
% shape functions and natural derivatives of the 4-node quadrilateral
N    = 0.25*[(1-xi)*(1-eta), (1+xi)*(1-eta), (1+xi)*(1+eta), (1-xi)*(1+eta)];
dNxi = 0.25*[-(1-eta),  (1-eta), (1+eta), -(1+eta);
             -(1-xi ), -(1+xi ), (1+xi ),  (1-xi )];
end

function plotfield(coord,conn,val,ttl)
figure('Color','w');
patch('Faces',conn,'Vertices',coord,'FaceVertexCData',val, ...
      'FaceColor','interp','EdgeColor','none');
axis equal tight; colormap(jet); colorbar;
title(ttl); xlabel('x (mm)'); ylabel('y (mm)');
end
