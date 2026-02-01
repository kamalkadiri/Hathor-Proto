function [cx, cz] = SampleInPolygon(area_locs, cx_min, cx_max, cz_min, cz_max, k)
%
% Randomly sample x and z coordinates given a polygon area
%
% Input: area_locs ------ a given polygon area (n by 2)
%        cx_min    ------ minimum bound in x
%        cx_max    ------ maximum bound in x
%        cz_min    ------ minimum bound in z
%        cz_max    ------ maximum bound in z
%        k         ------ number of points
%
% Output: cx  ------ randomly sampled x coordinate
%         cz  ------ randomly sampled z coordinate
%         
%-----------------------------------------------------------
% Author: Xiaolong Wei, 01/18/2022 at University of Houston.
%-----------------------------------------------------------
    
    cx = zeros(k, 1);
    cz = zeros(k, 1);

    parfor i=1:k   
        in = 0;
        while in == 0
            cx_tmp = unifrnd(cx_min, cx_max);
            cz_tmp = unifrnd(cz_min, cz_max);
            in = inpolygon(cx_tmp, cz_tmp, area_locs(:,1), area_locs(:,2))
        end   
        cx(i) = cx_tmp;
        cz(i) = cz_tmp;
    end

end