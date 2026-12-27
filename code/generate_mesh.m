%% generate_mesh.m
%  Creates input_file.txt (geometry, mesh, material, boundary conditions)
%  for the thermostructural plate problem (units: mm, N, MPa, W, C).
%
%  Plate ABCD : L = 76 mm (x), H = 50 mm (y)
%  Thermal BC : T = 100 C on left edge AC (x=0), T = 0 C on right edge BD (x=L)
%               top AB and bottom CD are insulated (natural BC, q = 0)
%  Mech. BC   : u = v = 0 on top edge AB and bottom edge CD, left/right free
clear; clc;

L  = 76;  H  = 50;          % plate size [mm]
nx = 38;  ny = 25;          % elements along x and y  (2 mm x 2 mm elements)

% ---- material data  (k converted: 45 W/m-K = 0.045 W/mm-K) ----
E = 2.0e5;  nu = 0.30;  alpha = 7.2e-6;  k = 0.045;  t = 1.0;  Tref = 0.0;

% ---- nodes ----
nn = (nx+1)*(ny+1);
xv = linspace(0,L,nx+1);  yv = linspace(0,H,ny+1);
nodes = zeros(nn,3);
for j = 1:ny+1
    for i = 1:nx+1
        n = (j-1)*(nx+1) + i;
        nodes(n,:) = [n, xv(i), yv(j)];
    end
end

% ---- connectivity (counter-clockwise) ----
ne = nx*ny;  elem = zeros(ne,5);  e = 0;
for j = 1:ny
    for i = 1:nx
        e  = e + 1;
        n1 = (j-1)*(nx+1) + i;   n2 = n1 + 1;
        n4 = n1 + (nx+1);        n3 = n4 + 1;
        elem(e,:) = [e n1 n2 n3 n4];
    end
end

% ---- boundary conditions ----
tbc = [];  mbc = [];
for n = 1:nn
    x = nodes(n,2);  y = nodes(n,3);
    if abs(x-0) < 1e-9, tbc = [tbc; n 100]; end    %#ok<AGROW>
    if abs(x-L) < 1e-9, tbc = [tbc; n   0]; end    %#ok<AGROW>
    if abs(y-0) < 1e-9 || abs(y-H) < 1e-9
        mbc = [mbc; n 1 0; n 2 0];                 %#ok<AGROW>
    end
end

% ---- write file ----
fid = fopen('input_file.txt','w');
fprintf(fid,'Thermostructural plate 76x50 mm, Q4 elements\n');
fprintf(fid,'%d %d %d %d\n', nn, ne, size(tbc,1), size(mbc,1));   % NNODE NELEM NTBC NMBC
fprintf(fid,'%g %g %g %g %g %g\n', E, nu, alpha, k, t, Tref);     % E nu alpha k t Tref
fprintf(fid,'%d %.6f %.6f\n', nodes');                            % id x y
fprintf(fid,'%d %d %d %d %d\n', elem');                           % id n1 n2 n3 n4
fprintf(fid,'%d %g\n', tbc');                                     % node  T_prescribed
fprintf(fid,'%d %d %g\n', mbc');                                  % node  dof(1=u,2=v)  value
fclose(fid);
fprintf('input_file.txt written: %d nodes, %d elements\n', nn, ne);
