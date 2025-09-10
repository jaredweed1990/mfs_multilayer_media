classdef Radsurf < handle
    % A Surface is either the upper-most or lower-most radiation
    % "layer" of the MFS cell schema
    % NOTE: The radiation surfaces are considered to have a downward
    % surface normal (negative z-direction).

    properties
        intf   % Function definition @f, @fdx, and @fdy
        npts   % Number of points used to generate surface targets
        cheby  % Use a chebychev quadrature scheme
        upward % Normal orientation
        pts    % (npts^2)x3 target points for the surface
        normal % (npts^2)x3 normal component of target points
    end

    methods
        function obj = Radsurf(intf, args)
            arguments; intf; args.npts=20; args.cheby=false; args.upward=false; end
            if ~isa(intf, 'Interface'); error('intf must be an Interface.'); end
            obj.intf   = intf;   
            obj.npts   = args.npts;
            obj.cheby  = args.cheby;
            obj.upward = args.upward;

            % Build the radsurf
            obj.build();
        end

        function build(obj)
            % Generate a quadrature for the target points
            quad = linspace(-0.5, 0.5, obj.npts);
            if obj.cheby; quad=-0.5+(1/2)*(cos(linspace(pi,0,obj.npts))+1); end                
            one          = ones(obj.npts^2, 1);
            [xpts, ypts] = meshgrid(quad, quad); x = xpts(:); y = ypts(:);
            % Create the target points and normal vectors
            obj.pts      = [x, y, obj.intf.zpos*one];
            obj.normal   = [0*one, 0*one, 2*(obj.upward-0.5)*one];
        end

        function draw(obj, args)
            arguments; obj; args.normals=false; end
            if isempty(obj.pts); error("No surface points to draw."); end

            % Draw the surface
            %tf = ishold;
            %if ~tf; hold on; end
            shape = reshape(obj.pts, obj.npts, obj.npts, 3);
            surf(shape(:,:,1), shape(:,:,2), shape(:,:,3), ...
                FaceColor='#7E2F8E', FaceAlpha=0.5, EdgeColor='none');
            scatter3(obj.pts(:,1), obj.pts(:,2), obj.pts(:,3), ...
                    LineWidth=1, MarkerEdgeColor='#7E2F8E', MarkerFaceColor='w', SizeData=2);
            if args.normals
                quiver3(obj.pts(:,1), obj.pts(:,2), obj.pts(:,3), ...
                        obj.normal(:,1), obj.normal(:,2), 0.1*obj.normal(:,3), ...
                        0, 'k', LineWidth=1, MaxHeadSize=0.2);
            end
            %if ~tf; hold off; end
        end

    end
end