function ellipse_locs = EllipseTrack(rx, ry, ang, cx, cy)

% Compute coordinates of bounds for all ellipses

% Input: rx   ------ semi major axis
%        ry   ------ semi minor axis
%        ang  ------ angle (counter clockwise)
%        cx   ------ x of center
%        cy   ------ y of center
%
%
% Output: ellipse_locs  ------ coordinates of bounds for all ellipses (n by 2)
%         
%-----------------------------------------------------------
% Author: Xiaolong Wei, 12/22/2021 at University of Houston.
%-----------------------------------------------------------

    theta = 0 : 0.03 : 2*pi;
    j = length(ang);
    k = length(theta);
        
    ellipse_locs = zeros(j*k, 2);
    
    for i = 1 : j
        
        x = rx(i) * cos(theta);
        y = ry(i) * sin(theta);
        
        alpha = ang(i);
        
        R  = [cos(alpha) -sin(alpha); ...
              sin(alpha)  cos(alpha)];
          
        r_coords = R * [x ; y];  
        
        x_locs = r_coords(1,:)' + cx(i);     % extract the rotated x coordinates
        y_locs = r_coords(2,:)' + cy(i);      % extract the rotated y coordinates
       
        ellipse_locs(k*(i-1)+1:k*i, 1) = x_locs;
        ellipse_locs(k*(i-1)+1:k*i, 2) = y_locs;
        
    end
    
end