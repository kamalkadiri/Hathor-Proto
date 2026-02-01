function G = ComputeSensitivityGravity3D(Mesh, Survey)
% Calculate sensitivity matrix
% Input: Struct of Mesh and Survey
% X: easting
% Y: northing
% Z: down
%----------------------------------------------------------
% Author: Xiaolong Wei, 01/31/2022 at University of Houston.
%----------------------------------------------------------

x_loc = Survey.xyz_locs(:,1);               % X coordinates of observed gravity
y_loc = Survey.xyz_locs(:,2);               % Y coordinates of observed gravity
z_loc = Survey.xyz_locs(:,3);               % Z coordinates of observed gravity
n_dobs = Survey.nd;              % Number of observed gravity data

ncx = Mesh.ncx;                 % Number of cells in easting direction
ncy = Mesh.ncy;                 % Number of cells in northing direction
ncz = Mesh.ncz;                 % Number of cells in depeth direction
n_cell = Mesh.nc;               % Number of model cells

G = zeros(n_dobs,n_cell);        % G stores sensitivity

i_cell = 0;
for i = 1:ncy
    yb = Mesh.mody(i);  ye = Mesh.mody(i+1); % South-North
    for j = 1:ncx
        xb = Mesh.modx(j);  xe = Mesh.modx(j+1); % West-East
        for k = 1:ncz
            zb = Mesh.modz(k); ze = Mesh.modz(k+1); % Depth (down)
            i_cell = i_cell + 1;
            grav = GravityKernel3D(xb,xe,yb,ye,zb,ze,x_loc,y_loc,z_loc);
            G(:,i_cell) = grav;
        end
    end
end


end