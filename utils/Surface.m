classdef Surface < handle
    % Surface is a representative surface of an interface separating two
    % Media (layers) within the MFS cell formulation.

    properties
        intf    % Interface handle containing @f, @fdx, @fdy and zpos
        npts    % npts^2 points used to discretize surface targets
        theta   % Azimuthal rotation angle for tau vector alignment
        pts     % Set of {x,y,z} target points for the surface
        tau     % Primary tangential component vectors of <pts>
        sigma   % Secondary tangential component vectors of <pts>
        normal  % Normal component vectors of <pts>
    end

    methods
        function obj = Surface(intf, args)
            arguments; intf; args.npts=20; args.theta=0; end
            if ~isa(intf, 'Interface'); error('intf must be an Interface.'); end
            obj.intf = intf;
            obj.npts = args.npts;
            obj.theta = args.theta;

            % Build the Surface
            obj.build();
        end

        function rtn = fz(obj, x, y)
            % Accessor function for assigned Interface's fz() definition
            rtn = obj.intf.fz(x,y);
        end

        function build(obj)
            % Generate a quadrature for the target points
            quad    = linspace(-0.5, 0.5, obj.npts);
            one     = ones(obj.npts^2, 1);
            zero    = 0*one;
            [yp,xp] = meshgrid(quad, quad); x=xp(:); y=yp(:);
            
            % Create the target points
            obj.pts = obj.intf.fpoints(x,y);

            % Create the primary component vector with theta rotation
            ct = cos(obj.theta);
            st = sin(obj.theta);
            fx = obj.intf.fdx(x,y);
            fy = obj.intf.fdy(x,y);
            
            % Rotated tangent: [cos(theta), sin(theta), fx*cos(theta) + fy*sin(theta)]
            obj.tau = [ct*one, st*one, ct*fx + st*fy];
            obj.tau = obj.tau ./ vecnorm(obj.tau, 2, 2);
            
            % Create the normal component vector
            obj.normal = [-fx, -fy, one];
            obj.normal = obj.normal ./ vecnorm(obj.normal, 2, 2);

            % Create the secondary component vector: n x tau
            obj.sigma = [obj.normal(:,2).*obj.tau(:,3) - obj.normal(:,3).*obj.tau(:,2), ...
                         obj.normal(:,3).*obj.tau(:,1) - obj.normal(:,1).*obj.tau(:,3), ...
                         obj.normal(:,1).*obj.tau(:,2) - obj.normal(:,2).*obj.tau(:,1)];
            obj.sigma = obj.sigma ./ vecnorm(obj.sigma, 2, 2);
        end

        function draw(obj, args)
            arguments; obj; args.shift=[0 0 0]; args.mesh=false; end
            if isempty(obj.pts); error("No surface to draw."); end
            hold on;

            % Draw the surface
            spts = obj.pts + args.shift;
            shape = reshape(spts, obj.npts, obj.npts, 3);
            x=shape(:,:,1); y=shape(:,:,2); z=shape(:,:,3);
            if args.mesh
                surf(x,y,z, FaceColor='k', FaceAlpha=0.4, EdgeColor='k', EdgeAlpha=0.2);
            else
                surf(x,y,z, FaceColor='interp', FaceAlpha=0.7, EdgeColor='none');
            end
            hold off;
        end
    end
end