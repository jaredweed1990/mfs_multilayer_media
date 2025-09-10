function inside = inpolygon3d(polygon, pts)
% res=50;
% theta = 0:(2*pi)/(res-1):2*pi;
% phi = 0:pi/(res-1):pi;
% x = zeros(res*res,1);
% y = zeros(res*res,1);
% z = zeros(res*res,1);
% radius=1;
% for i=1:res
%     for j=1:res
%         x(j+(i-1)*res) = radius*sin(phi(i))*cos(theta(j));
%         y(j+(i-1)*res) = radius*sin(phi(i))*sin(theta(j));
%         z(j+(i-1)*res) = radius*cos(phi(i));
%     end
% end
% 
% xyz = rand(3, n); % Generate random points
    tmp = unique(polygon, 'rows');
    tri = delaunayn(tmp); % Generate delaunay triangulization
    tn = tsearchn(tmp, tri, pts); % Determine which triangle point is within
    inside = ~isnan(tn); % Convert to logical vector

% figure
% scatter3(x,y,z)
% hold on
% scatter3(xyz(1,:), xyz(2,:), xyz(3,:), 'rx')
% 
% 
% xyz(:,~IsInside)=[];
% figure
% scatter3(x,y,z)
% hold on
% scatter3(xyz(1,:), xyz(2,:), xyz(3,:), 'rx')
end