function Mesh = ReadMesh3D(meshfile)

% Read mesh file

% Input: meshfile in UBC format

% Output: ncx  ------ Number of cells in x (easting)
%         ncy  ------ Number of cells in y (northing)
%         ncz  ------ Number of cells in z (depth)
%         notx ------ Easting coordinate of the top south west corner
%         noty ------ Northing coordinate of the top south west corner
%         notz ------ Elevation of the top south west corner
%         modx ------ Node coordinate in x
%         mody ------ Node coordinate in y
%         modz ------ Node coordinate in z
%         cwx  ------ Cell width in x (easting)
%         cwy  ------ Cell width in y (northing)
%         cwz  ------ Cell width in z (depth)
%         nc   ------ Total number of cells
%         cell_centers ------ Center locations of cells (x, y, z)

%----------------------------------------------------------
% Author: Xiaolong Wei, 01/29/2022 at University of Houston.
%----------------------------------------------------------

fid = fopen(meshfile,'r');

tmp1 = fscanf(fid,'%d',[1,3]);

ncx = tmp1(1);
ncy = tmp1(2);
ncz = tmp1(3);

tmp2 = fscanf(fid,'%f',[1,3]);

notx = tmp2(1);
noty = tmp2(2);
notz = tmp2(3);

cell_size = [];

while numel(cell_size)~=ncx+ncy+ncz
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
cwy = cell_size(ncx+1:ncx+ncy,1);
cwz = cell_size(ncx+ncy+1:end,1);

fclose(fid);

ccx = zeros(ncx, 1);
modx = zeros(ncx+1, 1);
for i = 1:ncx
    modx(i+1) = modx(i) + cwx(i,1);
    ccx(i) = (modx(i)+modx(i+1))/2;
end

ccy = zeros(ncy, 1);
mody = zeros(ncy+1, 1);
for i = 1:ncy
    mody(i+1) = mody(i) + cwy(i,1);
    ccy(i) = (mody(i)+mody(i+1))/2;
end

ccz = zeros(ncz, 1);
modz = zeros(ncz+1, 1);
for i = 1:ncz
    modz(i+1) = modz(i) + cwz(i,1);
    ccz(i) = (modz(i)+modz(i+1))/2;
end

cx = kron(ones(ncy, 1), kron(ccx, ones(ncz, 1)));
cy = kron(ccy, kron(ones(ncx, 1), ones(ncz, 1)));
cz = kron(ones(ncy, 1), kron(ones(ncx, 1), ccz));

Mesh.ncx = ncx;
Mesh.ncy = ncy;
Mesh.ncz = ncz;
Mesh.notx = notx;
Mesh.noty = noty;
Mesh.notz = notz;
Mesh.modx = modx+notx;
Mesh.mody = mody+noty;
Mesh.modz = modz-notz;
Mesh.cwx = cwx;
Mesh.cwy = cwy;
Mesh.cwz = cwz;
Mesh.nc = ncx*ncy*ncz;
Mesh.ccx = ccx+notx;
Mesh.ccy = ccy+noty;
Mesh.ccz = ccz-notz;
Mesh.cell_centers = [cx, cy, cz];

end