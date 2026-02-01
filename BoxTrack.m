function box_locs = BoxTrack(l, h, ang, cx, cy)

% Compute coordinates of bounds for all ellipses

% Input: l    ------ length
%        h    ------ height
%        ang  ------ angle (counter clockwise)
%        cx   ------ x of center
%        cy   ------ y of center
%
%
% Output: box_locs  ------ coordinates of bounds for all boxes (n by 2)
%         
%-----------------------------------------------------------
% Author: Xiaolong Wei, 12/25/2021 at University of Houston.
%-----------------------------------------------------------

    k = length(ang);
    n = 50; % Number of points in each edge, one rectangle has 4*n points

    box_locs = zeros(4*n*k, 2);

    for i = 1 : k

        edge_locs_x = linspace(-l(i)/2,l(i)/2,n)';
        edge_locs_y = linspace(-h(i)/2,h(i)/2,n)';

        edge_low_locs = [edge_locs_x, -h(i)/2*ones(n,1)];
        edge_high_locs = [edge_locs_x, h(i)/2*ones(n,1)];

        edge_left_locs = [-l(i)/2*ones(n,1), edge_locs_y];
        edge_right_locs = [l(i)/2*ones(n,1), edge_locs_y];

        alpha = ang(i);

        R  = [cos(alpha) -sin(alpha); ...
              sin(alpha)  cos(alpha)];

        locs = [edge_low_locs; edge_right_locs; ...
                edge_high_locs; edge_left_locs];  

        r_coords = R * locs';

        x_locs = r_coords(1,:)' + cx(i);     % extract the rotated x coordinates
        y_locs = r_coords(2,:)' + cy(i);     % extract the rotated y coordinates

    %     locs = locs  + [cx(i) cy(i)];

        box_locs(4*n*(i-1)+1:4*n*i, 1) = x_locs;
        box_locs(4*n*(i-1)+1:4*n*i, 2) = y_locs;

    end