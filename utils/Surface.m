classdef Surface < handle
    % A Surface is a separation between two layers of the MFS cell
    % schema, defined as a periodic function on the unit domain

    properties
        intf    % Interface object including function definitions and zpos
        npts    % Number of points used to generate surface targets
        pts     % (npts^2)x3 target points for the surface
        sigma   % (npts^2)x3 tangential component of target points
        tau     % (npts^2)x3 tangential component of target points
        normal  % (npts^2)x3 normal component of target points
    end

    methods
        function obj = Surface(intf, args)
            arguments; intf; args.npts=20; end
            if ~isa(intf, 'Interface'); error('intf must be an Interface.'); end
            obj.intf = intf;
            obj.npts = args.npts;

            % Build the surface
            obj.build();
        end

        function rtn = fz(obj, x, y)
            rtn = obj.intf.fz(x,y);
        end

        function build(obj)
            % Generate a quadrature for the target points
            quad         = linspace(-0.5, 0.5, obj.npts);
            one          = ones(obj.npts^2, 1);
            [ypts, xpts] = meshgrid(quad, quad); x=xpts(:); y=ypts(:);
            
            % Create the target points and component vectors
            obj.pts      = obj.intf.fpoints(x,y);
            obj.tau      = [one, 0*one, obj.intf.fdx(x,y)]./vecnorm([one, obj.intf.fdx(x,y)],2,2);
            obj.sigma    = [0*one, one, obj.intf.fdy(x,y)]./vecnorm([one, obj.intf.fdy(x,y)],2,2);
            obj.normal   = [-obj.intf.fdx(x,y), -obj.intf.fdy(x,y), one]./vecnorm([-obj.intf.fdx(x,y), -obj.intf.fdy(x,y), one],2,2);
        end

        function draw(obj, args)
            arguments; obj; args.shift=[0 0 0]; args.mesh=false; end
            if isempty(obj.pts); error("No surface to draw."); end

            % Draw the surface
            spts = obj.pts + args.shift;
            shape = reshape(spts, obj.npts, obj.npts, 3);
            x=shape(:,:,1); y=shape(:,:,2); z=shape(:,:,3);
            if args.mesh
                surf(x,y,z, FaceColor='w', EdgeColor='k');
            else
                surf(x,y,z, FaceColor='interp', FaceAlpha=0.7, EdgeColor='none');
            end
        end
    end
end