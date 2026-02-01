function grav=GravityKernel3D(xb,xe,yb,ye,zb,ze,x,y,z)
%
% function grav=gden(xb,xe,yb,ye,zb,ze,x,y,z,rho)
%
% calculate the vertical gravity field due to a uniform 
% cuboidal prism with density rho.
%
% Inputs:
% xb, xe: beginning and ending x-coord (i.e., west-east) of the prism
% yb, ye: beginning and ending y-coord (i.e., south-north) of the prism
% zb, ze: beginning and ending z-coord (i.e., vertical down) of the prism
%
% x,y,z:  observation stored in arrays.
%
% rho:    density contrast of the prism
%
% Outout:
% grav:   gravity anomaly (array has the same shape as x, y, or z)
%
%------------------------------------------------------------------

gcons=6.672E-03;

x1=xb-x; x2=xe-x;
y1=yb-y; y2=ye-y;
z1=zb-z; z2=ze-z;

x1s=x1.*x1;
x2s=x2.*x2;
y1s=y1.*y1;
y2s=y2.*y2;
z1s=z1.*z1;
z2s=z2.*z2;

grav=-(- fnode(x1, y1, z1, x1s, y1s, z1s) ...
       + fnode(x2, y1, z1, x2s, y1s, z1s) ...
       + fnode(x1, y2, z1, x1s, y2s, z1s) ...
       - fnode(x2, y2, z1, x2s, y2s, z1s) ...
       + fnode(x1, y1, z2, x1s, y1s, z2s) ...
       - fnode(x2, y1, z2, x2s, y1s, z2s) ...
       - fnode(x1, y2, z2, x1s, y2s, z2s) ...
       + fnode(x2, y2, z2, x2s, y2s, z2s) )*gcons;

% end of gden

function corner=fnode(x, y, z, xs, ys, zs)

rt=sqrt(xs + ys + zs);
top=x + y + rt;
corner= x.*log(y + rt) + y.*log(x + rt) + 2.0D0*z.*atan2(top, z);

% end of fnode

