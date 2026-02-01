function cov_mat = ModelCov(Mesh, std_mat, corr_len_x, corr_len_z)

% Compute model covariance matrix (Jordi et al., 2018, GJI)

% Input: Mesh       ------ Mesh structure
%        std_mat    ------ Standard deviation matrix
%        corr_len_x ------ Correlation length in x (easting) direction
%        corr_len_z ------ Correlation length in z (depth) direction

% Output: Model covariance matrix

%-----------------------------------------------------------
% Author: Xiaolong Wei, 11/14/2021 at University of Houston.
%-----------------------------------------------------------

    Dx = Mesh.cwx(round(Mesh.ncx/2));   % cell width in x direction
    Dz = Mesh.cwz(round(Mesh.ncz/2));   % cell width in z direction
    
    ncx = Mesh.ncx;
    ncz = Mesh.ncz;

    cov_mat = zeros(Mesh.nc, Mesh.nc);  % model covariance matrix

    for icol = 1:ncx
        for irow = 1:ncz
           ind_i = ncz*(icol-1)+ irow;  % Index of column
           sigma_i = std_mat(irow,icol);
           for jcol = 1:ncx
               for jrow = 1:ncz
                  ind_j = ncz*(jcol-1)+ jrow; % Index of row
                  sigma_j = std_mat(jrow,jcol);

                  Hx = (jcol-icol)*Dx;  % horizontal distance between cells i and j
                  Hz = (jrow-irow)*Dz;  % vertical distance between cells i and j

                  tmp1 = (Hx/corr_len_x)^2 + (Hz/corr_len_z)^2;
                  tmp2 = exp(-3*sqrt(tmp1));

                  cov_mat(ind_j,ind_i) = sigma_i*sigma_j*tmp2;
               end
           end
        end
    end



end