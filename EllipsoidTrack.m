function ellipse_locs = EllipsoidTrack(cx, cy, cz, rx, ry, rz, ang, direction)

% Compute coordinates of surfaces for all ellipsoids

% Input: cx   ------ x of center (n by 1)
%        cy   ------ y of center (n by 1)
%        cz   ------ z of center (n by 1)
%        rx   ------ semi major axis (n by 1)
%        ry   ------ semi minor axis (n by 1)
%        rz   ------ semi minor axis (n by 1)
%        ang  ------ angle (counter clockwise) (n by 1)
%        direction ------ rotation direction (n by 3) e.g., [1 0 0; 0 1 1]
%
% Output: ellipse_locs  ------ coordinates of surfaces for all ellipsoids (n by 3)
%         
%-----------------------------------------------------------
% Author: Xiaolong Wei, 02/01/2021 at University of Houston.
%-----------------------------------------------------------
    
    % Number of  faces used in MATLAB function 'ellipsoid'
    n = 20;
    n_points = (n+1)^2; % Number of data points used to parameterize surface of ellipsoid
    
    % Number of ellipsoid
    k = length(cx);
        
    ellipse_locs = zeros(k*n_points, 3);
    
    for i = 1 : k
        
        [X,Y,Z] = ellipsoid(cx(i),cy(i),cz(i),rx(i),ry(i),rz(i), n);
        figure('Visible', 'off');
        S=surfl(X,Y,Z);
        rotate(S,direction(i,:),ang(i))
        x = reshape(S.XData, [], 1);
        y = reshape(S.YData, [], 1);
        z = reshape(S.ZData, [], 1);
       
        ellipse_locs(n_points*(i-1)+1:n_points*i, 1) = x;
        ellipse_locs(n_points*(i-1)+1:n_points*i, 2) = y;
        ellipse_locs(n_points*(i-1)+1:n_points*i, 3) = z;
        
    end
    
end