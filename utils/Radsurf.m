classdef Radsurf < handle
    % Radsurf is a ficticious surface that is placed a distance away
    % from the outermost interfaces which represent the far-field inward
    % and outward radiation.
    %
    % NOTE: Radiation interfaces are by default set with downward-facing
    % surface normals (negative z-direction) and use a uniform quadrature.

    properties
        intf   % Interface handle containing @f, @fdx, @fdy and zpos
        npts   % npts^2 points used to discretize surface targets
        cheby  % Use a Chebychev quadrature scheme
        upward % Use an upward surface normal
        pts    % Set of {x,y,z} target points for the surface
        normal % Normal component vectors of <pts>
    end

    methods
        function obj = Radsurf(intf, args)
            arguments; intf; args.npts=20; args.cheby=false; args.upward=false; end
            if ~isa(intf, 'Interface'); error('intf must be an Interface.'); end
            obj.intf   = intf;   
            obj.npts   = args.npts;
            obj.cheby  = args.cheby;
            obj.upward = args.upward;

            % Build the Radsurf
            obj.build();
        end

        function build(obj)
            % Generate a quadrature for the target points
            quad = linspace(-0.5, 0.5, obj.npts);
            if obj.cheby; quad=-0.5+(1/2)*(cos(linspace(pi,0,obj.npts))+1); end                
            one     = ones(obj.npts^2, 1);
            zero    = 0*one;
            [xp,yp] = meshgrid(quad, quad); x=xp(:); y=yp(:);
            
            % Create the target points and normal vectors
            obj.pts    = [x, y, obj.intf.zpos*one];
            obj.normal = [zero, zero, 2*one*(obj.upward-0.5)];
        end

        function draw(obj, args)
            arguments; obj; args.normals=false; end
            if isempty(obj.pts); error("No surface points to draw."); end
            sz = 0.02; % Scale of component vectors
            x=obj.pts(:,1); y=obj.pts(:,2); z=obj.pts(:,3);
            hold on;

            % Draw the target points
            scatter3(x, y, z, 6, 'o', 'filled', MarkerEdgeColor='none', ...
                MarkerFaceColor='#7E2F8E', MarkerFaceAlpha=0.8);

            % Draw the component vectors
            if args.normals
                quiver3(x, y, z, sz*obj.normal(:,1), sz*obj.normal(:,2), sz*obj.normal(:,3), ...
                        'b', 'LineWidth', 1, 'AutoScale', 'off');
            end
            hold off;
        end
    end
end