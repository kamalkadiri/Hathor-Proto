function triangle_locs = TriangleTrack(l, ang, cx, cy)

% Compute coordinates of bounds for all ellipses

% Input: l    ------ edge length
%        ang  ------ angle (counter clockwise)
%        cx   ------ x of center
%        cy   ------ y of center
%
%
% Output: triangle_locs  ------ coordinates of bounds for all triangles (n by 2)
%         
%-----------------------------------------------------------
% Author: Xiaolong Wei, 12/26/2021 at University of Houston.
%-----------------------------------------------------------

    f_edge_left = @(x,l) (tan(pi/3)*x + 0.5*l/cos(pi/6));
    f_edge_right = @(x,l) (-tan(pi/3)*x + 0.5*l/cos(pi/6));
    
    k = length(ang);
    n = 50; % Number of points in each edge, one triangle has 3*n points

    triangle_locs = zeros(3*n*k, 2);

    for i = 1 : k
        
%         corner_top = [0, 0.5*l(i)/cos(pi/6)];
%         corner_bottom_left = [-l(i)/2, -0.5*l(i)*tan(pi/6)];
%         corner_bottom_right = [l(i)/2, -0.5*l(i)*tan(pi/6)];

        edge_bottom_x = linspace(-l(i)/2, l(i)/2, n)';
        edge_bottom_y = -0.5*l(i)*tan(pi/6)*ones(n,1);

        edge_left_x = linspace(-l(i)/2, 0, n)';
        edge_left_y = f_edge_left(edge_left_x, l(i));

        edge_right_x = linspace(0, l(i)/2, n)';
        edge_right_y = f_edge_right(edge_right_x, l(i));

        locs = [edge_bottom_x, edge_bottom_y; ...
                edge_right_x, edge_right_y; ...
                edge_left_x, edge_left_y];

        alpha = ang(i);

        R  = [cos(alpha) -sin(alpha); ...
              sin(alpha)  cos(alpha)];

        r_coords = R * locs';

        x_locs = r_coords(1,:)' + cx(i);     % extract the rotated x coordinates
        y_locs = r_coords(2,:)' + cy(i);     % extract the rotated y coordinates

        triangle_locs(3*n*(i-1)+1:3*n*i, 1) = x_locs;
        triangle_locs(3*n*(i-1)+1:3*n*i, 2) = y_locs;

    end