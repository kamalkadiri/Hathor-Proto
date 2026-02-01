function Mesh = ReadMesh(meshfile)

% Read mesh file

% Input: meshfile in UBC format

% Output: ncx  ------ Number of cells in x (easting)
%         ncz  ------ Number of cells in z (depth)
%         notx ------ Easting coordinate of the top left corner
%         notz ------ Elevation of the top left corner
%         modx ------ Node coordinate in x
%         modz ------ Node coordinate in z
%         cwx  ------ Cell width in x (easting)
%         cwz  ------ Cell width in z (depth)
%         nc   ------ Total number of cells
%         cell_centers ------ Center locations of cells (x, z)

%----------------------------------------------------------
% Author: Xiaolong Wei, 11/14/2021 at University of Houston.
%----------------------------------------------------------

fid = fopen(meshfile,'r');

tmp1 = fscanf(fid,'%d',[1,2]);

ncx = tmp1(1);
ncz = tmp1(2);

tmp2 = fscanf(fid,'%f',[1,2]);

notx = tmp2(1);
notz = tmp2(2);

cell_size = [];

while numel(cell_size)~=ncx+ncz
    tmp = fscanf(fid,'%f',1);
    if size(tmp,1)~=0
       cell_size = [cell_size;tmp];
    else
       dum = fscanf(fid,'%c',1);  
       tmp2 = fscanf(fid,'%f',1);
       cell_size = [cell_size(1:end-1,1);tmp2*ones(ceil(cell_size(end,1)),1)];
    end
end

cwx = cell_size(1:ncx,1);
cwz = cell_size(ncx+1:end,1);

fclose(fid);

ccx = zeros(ncx, 1);
modx = zeros(ncx+1, 1);
for i = 1:ncx
    modx(i+1) = modx(i) + cwx(i,1);
    ccx(i) = (modx(i)+modx(i+1))/2;
end

ccz = zeros(ncz, 1);
modz = zeros(ncz+1, 1);
for i = 1:ncz
    modz(i+1) = modz(i) + cwz(i,1);
    ccz(i) = (modz(i)+modz(i+1))/2;
end

cx = kron(ccx, ones(ncz, 1));
cz = kron(ones(ncx, 1), ccz);

Mesh.ncx = ncx;
Mesh.ncz = ncz;
Mesh.notx = notx;
Mesh.notz = notz;
Mesh.modx = modx+notx;
Mesh.modz = modz-notz;
Mesh.cwx = cwx;
Mesh.cwz = cwz;
Mesh.nc = ncx*ncz;
Mesh.ccx = ccx+notx;
Mesh.ccz = ccz-notz;
Mesh.cell_centers = [cx+notx, cz-notz];

end