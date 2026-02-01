function G = ComputeSensitivityGravity(Mesh, Survey)

% Calculate sensitivity matrix for gravity inversion. 

gcons = 6.672E-03;               % 6.672E-08: cm^3 g^-1 sec^-2, output Gal; 6.672E-05 output mGal
x_loc  = Survey.x;               % X coordinates of observed gravity
z_loc  = Survey.z;               % Z coordinates of observed gravity
n_obs  = Survey.nd;              % Number of observed gravity data

n_row  = Mesh.ncz;               % Number of rows in the model
n_col  = Mesh.ncx;               % Number of columns in the model
n_cell = Mesh.nc;                % Number of model cells

notx = Mesh.notx;
notz = Mesh.notz;

cwx = Mesh.cwx;
cwz = Mesh.cwz;

G = zeros(n_obs,n_cell);         % G stores sensitivity

for k = 1:n_obs
    xloc_tmp = x_loc(k,1);       % X coordinate for k^th observed data
    zloc_tmp = z_loc(k,1);       % Z coordinate for k^th observed data
        
    for j = 1:n_col
        x2   = notx + sum(cwx(1:j,1));     % X coordinate of the right boundary for cell (i,j) 
        x1   = x2 - cwx(j,1);              % X coordinate of the left boundary for cell (i,j)
        dis_lft = xloc_tmp - x1;           % Horizontal distance from observation location to the left boundary of cell
        dis_rit = xloc_tmp - x2;           % Horizontal distance from observation location to the right boundary of cell
        
        for i = 1:n_row
            zbtm = notz + sum(cwz(1:i,1));         % Z coordinate of the bottom of cells in i^th row, i.e. z2 in the formula
            ztop = zbtm - cwz(i,1);                % Z coordinate of the top of cells in i^th row, i.e. z1 in the formula
            dis_top = ztop - zloc_tmp;             % Vertical distance from the top to observation point, i.e. D1
            dis_btm = zbtm - zloc_tmp;             % Vertical distance from the bottom to the measurement, i.e. D2
            
            f1 = dis_lft*log((dis_btm^2+dis_lft^2)/(dis_top^2+dis_lft^2));
            f2 = dis_rit*log((dis_btm^2+dis_rit^2)/(dis_top^2+dis_rit^2));
            f3 = 2*dis_btm*(atan(dis_lft/dis_btm)-atan(dis_rit/dis_btm));
            f4 = 2*dis_top*(atan(dis_lft/dis_top)-atan(dis_rit/dis_top));
            
            G(k, (j-1)*n_row+i) = gcons*(f1-f2+f3-f4); 
        end
    end
end

end



