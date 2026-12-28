classdef Source < handle
    % Source is an artificial representation of source points offset from
    % the surface of a Surface (interface) within the MFS cell formulation. 
    % Dependent on the structure of the MFS cell, Source representations
    % can have positive-offset and/or negative-offset source points from
    % the interface.
    %
    % NOTE: Source points are offset from the interface in the normal
    % direction and have the same polarity as their interface counterparts.

    properties
        intf   % Interface handle containing @f, @fdx, @fdy and zpos
        npts   % npts^2 points used discretize surface targets
        offset % Normal offset of source points from surface
        orient % Tangent calculation method: 'fixed', 'diff', or 'weingarten'
        theta  % Azimuthal rotation angle for tau vector alignment
        U      % Upper artificial sources struct (see Source method)
        D      % Lower artificial sources struct (see Source method)
    end

    methods
        function obj = Source(intf, args)
            arguments
                intf
                args.npts=18
                args.offset=0.05
                args.orient='fixed'
                args.theta=0
            end
            if ~isa(intf, 'Interface'); error('intf must be an Interface.'); end
            if ~ismember(args.orient, {'fixed', 'diff', 'weingarten'})
                error('orient must be ''fixed'', ''diff'', or ''weingarten''.');
            end
            obj.intf   = intf;
            obj.npts   = args.npts;
            obj.offset = args.offset;
            obj.orient = args.orient;
            obj.theta  = args.theta;

            % Intialize upper and lower artificial sources
            s=struct(); s.pts=[]; s.tau=[]; s.sigma=[]; s.normal=[];
            obj.U=s; obj.D=s;

            % Build the source
            obj.build();
        end

        function build(obj)
            % Generate a quadrature for the source points
            quad    = linspace(-0.5, 0.5, obj.npts);
            one     = ones(obj.npts^2, 1);
            [yp,xp] = meshgrid(quad, quad); x=xp(:); y=yp(:);

            % Create the normal component vectors
            obj.U.normal = [-obj.intf.fdx(x,y), -obj.intf.fdy(x,y), one];
            obj.U.normal = obj.U.normal ./ vecnorm(obj.U.normal, 2, 2);
            obj.D.normal = obj.U.normal;

            % Create the source points
            points    = obj.intf.fpoints(x,y);
            obj.U.pts = points + obj.offset*obj.U.normal;
            obj.D.pts = points - obj.offset*obj.D.normal;
            
            % Create directional dirivatives by orientation method
            switch obj.orient
                
                % Finite differences on offset points
                case 'diff'
                    n = obj.npts;
                    pts3d.U = reshape(obj.U.pts, [n, n, 3]);
                    pts3d.D = reshape(obj.D.pts, [n, n, 3]);
                    dU.fx=zeros(n, n); dD.fx=zeros(n, n);
                    dU.fy=zeros(n, n); dD.fy=zeros(n, n);
                    
                    % fx for upper sources
                    dU.fx(1,:)     = (-3*pts3d.U(1,:,3) + 4*pts3d.U(2,:,3) - pts3d.U(3,:,3)) ./ (pts3d.U(3,:,1) - pts3d.U(1,:,1));
                    dU.fx(2:n-1,:) = (pts3d.U(3:n,:,3) - pts3d.U(1:n-2,:,3)) ./ (pts3d.U(3:n,:,1) - pts3d.U(1:n-2,:,1));
                    dU.fx(n,:)     = (3*pts3d.U(n,:,3) - 4*pts3d.U(n-1,:,3) + pts3d.U(n-2,:,3)) ./ (pts3d.U(n,:,1) - pts3d.U(n-2,:,1));
                    
                    % fx for lower sources
                    dD.fx(1,:)     = (-3*pts3d.D(1,:,3) + 4*pts3d.D(2,:,3) - pts3d.D(3,:,3)) ./ (pts3d.D(3,:,1) - pts3d.D(1,:,1));
                    dD.fx(2:n-1,:) = (pts3d.D(3:n,:,3) - pts3d.D(1:n-2,:,3)) ./ (pts3d.D(3:n,:,1) - pts3d.D(1:n-2,:,1));
                    dD.fx(n,:)     = (3*pts3d.D(n,:,3) - 4*pts3d.D(n-1,:,3) + pts3d.D(n-2,:,3)) ./ (pts3d.D(n,:,1) - pts3d.D(n-2,:,1));
                    
                    % fy for upper sources
                    dU.fy(:,1)     = (-3*pts3d.U(:,1,3) + 4*pts3d.U(:,2,3) - pts3d.U(:,3,3)) ./ (pts3d.U(:,3,2) - pts3d.U(:,1,2));
                    dU.fy(:,2:n-1) = (pts3d.U(:,3:n,3) - pts3d.U(:,1:n-2,3)) ./ (pts3d.U(:,3:n,2) - pts3d.U(:,1:n-2,2));
                    dU.fy(:,n)     = (3*pts3d.U(:,n,3) - 4*pts3d.U(:,n-1,3) + pts3d.U(:,n-2,3)) ./ (pts3d.U(:,n,2) - pts3d.U(:,n-2,2));

                    % fy for lower sources
                    dD.fy(:,1)     = (-3*pts3d.D(:,1,3) + 4*pts3d.D(:,2,3) - pts3d.D(:,3,3)) ./ (pts3d.D(:,3,2) - pts3d.D(:,1,2));
                    dD.fy(:,2:n-1) = (pts3d.D(:,3:n,3) - pts3d.D(:,1:n-2,3)) ./ (pts3d.D(:,3:n,2) - pts3d.D(:,1:n-2,2));
                    dD.fy(:,n)     = (3*pts3d.D(:,n,3) - 4*pts3d.D(:,n-1,3) + pts3d.D(:,n-2,3)) ./ (pts3d.D(:,n,2) - pts3d.D(:,n-2,2));
                    
                    % reshape back to target space
                    dU.fx = reshape(dU.fx, [n^2, 1]);
                    dD.fx = reshape(dD.fx, [n^2, 1]);
                    dU.fy = reshape(dU.fy, [n^2, 1]);
                    dD.fy = reshape(dD.fy, [n^2, 1]);
                
                % Analytical extension of surface using Weingarten mapping
                % i.e., z' = f(x,y) + offset/W
                case 'weingarten'
                    fx  = obj.intf.fdx(x,y);
                    fy  = obj.intf.fdy(x,y);
                    fxx = obj.intf.fdxx(x,y);
                    fxy = obj.intf.fdxy(x,y);
                    fyy = obj.intf.fdyy(x,y);
                    
                    % Normalization and its derivatives
                    W  = sqrt(fx.^2 + fy.^2 + 1);
                    Wx = (fx.*fxx + fy.*fxy);  % W * dW/dx
                    Wy = (fx.*fxy + fy.*fyy);  % W * dW/dy
                    
                    % Apply curvature corrections to offset surface derivatives
                    % dz/dr = fr - offset*Wr/W^3
                    dU.fx = fx - obj.offset*Wx./W.^3;
                    dD.fx = fx + obj.offset*Wx./W.^3;
                    dU.fy = fy - obj.offset*Wy./W.^3;
                    dD.fy = fy + obj.offset*Wy./W.^3;
                    
                % Fix the directional derivatives to the surface derivatives
                case 'fixed'
                    dU.fx = obj.intf.fdx(x,y);
                    dD.fx = obj.intf.fdx(x,y);
                    dU.fy = obj.intf.fdy(x,y);
                    dD.fy = obj.intf.fdy(x,y);
            end

            % Create the primary component vectors rotated by theta
            ct=cos(obj.theta); st=sin(obj.theta);
            obj.U.tau = [ct*one, st*one, ct*dU.fx + st*dU.fy];
            obj.U.tau = obj.U.tau ./ vecnorm(obj.U.tau, 2, 2);
            obj.D.tau = [ct*one, st*one, ct*dD.fx + st*dD.fy];
            obj.D.tau = obj.D.tau ./ vecnorm(obj.D.tau, 2, 2);

            % Create the secondary component vectors: n x tau
            obj.U.sigma = [obj.U.normal(:,2).*obj.U.tau(:,3) - obj.U.normal(:,3).*obj.U.tau(:,2), ...
                           obj.U.normal(:,3).*obj.U.tau(:,1) - obj.U.normal(:,1).*obj.U.tau(:,3), ...
                           obj.U.normal(:,1).*obj.U.tau(:,2) - obj.U.normal(:,2).*obj.U.tau(:,1)];
            obj.U.sigma = obj.U.sigma ./ vecnorm(obj.U.sigma, 2, 2);
            obj.D.sigma = obj.U.sigma;
        end

        function draw(obj, args)
            arguments; obj; args.U=true; args.D=true; args.vectors=false; end;
            if isempty(obj.U.pts); error("No sources to draw."); end
            sz=0.03; % Scale of component vectors
            xu=obj.U.pts(:,1); yu=obj.U.pts(:,2); zu=obj.U.pts(:,3);
            xd=obj.D.pts(:,1); yd=obj.D.pts(:,2); zd=obj.D.pts(:,3);
            hold on;
            
            % Draw the upper source points
            if args.U
                scatter3(xu, yu, zu, 20, 'o', 'filled', MarkerEdgeColor='none', ...
                    MarkerFaceColor='#000000', MarkerFaceAlpha=0.8);
                
                % Draw the components vectors
                if args.vectors
                    quiver3(xu, yu, zu, sz*obj.U.tau(:,1), sz*obj.U.tau(:,2), ...
                        sz*obj.U.tau(:,3), 'r', 'LineWidth', 3, 'AutoScale', 'off');
                    quiver3(xu, yu, zu, sz*obj.U.sigma(:,1), sz*obj.U.sigma(:,2), ...
                        sz*obj.U.sigma(:,3), 'b', 'LineWidth', 3, 'AutoScale', 'off');
                    %quiver3(xu, yu, zu, sz*obj.U.normal(:,1), sz*obj.U.normal(:,2), ...
                    %    sz*obj.U.normal(:,3), 'g', 'LineWidth', 2, 'AutoScale', 'off');
                end
            end

            % Draw the lower source points
            if args.D
                scatter3(xd, yd, zd, 20, 'o', 'filled', MarkerEdgeColor='none', ...
                    MarkerFaceColor='#000000', MarkerFaceAlpha=0.8);
                
                % Draw the components vectors
                if args.vectors
                    quiver3(xd, yd, zd, sz*obj.D.tau(:,1), sz*obj.D.tau(:,2), ...
                        sz*obj.D.tau(:,3), 'r', 'LineWidth', 3, 'AutoScale', 'off');
                    quiver3(xd, yd, zd, sz*obj.D.sigma(:,1), sz*obj.D.sigma(:,2), ...
                        sz*obj.D.sigma(:,3), 'b', 'LineWidth', 3, 'AutoScale', 'off');
                    %quiver3(xd, yd, zd, sz*obj.D.normal(:,1), sz*obj.D.normal(:,2), ...
                    %    sz*obj.D.normal(:,3), 'g', 'LineWidth', 2, 'AutoScale', 'off');
                end
            end
            axis equal; hold off;
        end
    end
end