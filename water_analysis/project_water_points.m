function uv=project_water_points(p,R,t,in)
% Forward Brown distortion on normalized rays; MATLAB 1-based pixel centers.
cam=p*R.'+t.'; x=cam(:,1)./cam(:,3); y=cam(:,2)./cam(:,3); rho=x.^2+y.^2;
k=in.RadialDistortion; tan=in.TangentialDistortion; radial=1+rho.*(k(1)+rho.*(k(2)+rho*k(3)));
uv=[x.*radial+2*tan(1)*x.*y+tan(2)*(rho+2*x.^2), ...
    y.*radial+tan(1)*(rho+2*y.^2)+2*tan(2)*x.*y].*in.FocalLength+in.PrincipalPoint;
end
