classdef Source < handle
    % A Source is a separation between two layers of the MFS cell
    % schema, defined as a periodic function on the unit domain

    properties
        intf    % Interface object including function definitions and zpos
        npts    % Number of points used to generate surface targets
        offset  % Offset of source points from surface
        outward % Offset the source points using the outward normal    
        U       % Upper artificial source struct
        D       % Lower artificial source struct
    end

    methods
        function obj = Source(intf, args)
            arguments
                intf
                args.npts=18
                args.offset=0.05
                args.outward=false
            end
            if ~isa(intf, 'Interface'); error('intf must be an Interface.'); end
            obj.intf    = intf;
            obj.npts    = args.npts;
            obj.offset  = args.offset;
            obj.outward = args.outward;

            % Intialize upper/lower artificial sources
            s=struct(); s.pts=[]; s.tau=[]; s.sigma=[]; s.normal=[];
            obj.U=s; obj.D=s;

            % Build the source
            obj.build();
        end

        function build(obj)
            % Generate a quadrature for the source points
            quad         = linspace(-0.5, 0.5, obj.npts);
            one          = ones(obj.npts^2, 1);
            [ypts, xpts] = meshgrid(quad, quad); x=xpts(:); y=ypts(:);

            % Create the source component vectors
            obj.U.tau    = [one, 0*one, obj.intf.fdx(x,y)]./vecnorm([one, obj.intf.fdx(x,y)],2,2);
            obj.U.sigma  = [0*one, one, obj.intf.fdy(x,y)]./vecnorm([one, obj.intf.fdy(x,y)],2,2);
            obj.U.normal = [-obj.intf.fdx(x,y), -obj.intf.fdy(x,y), one]./vecnorm([-obj.intf.fdx(x,y), -obj.intf.fdy(x,y), one],2,2);
            obj.D.tau    = obj.U.tau;
            obj.D.sigma  = obj.U.sigma;
            obj.D.normal = obj.U.normal;

            % Create the source points
            points  = obj.intf.fpoints(x,y);
            ioffset = [obj.offset,obj.offset,obj.offset];
            if obj.outward
                obj.U.pts = points + ioffset.*obj.U.normal;
                obj.D.pts = points - ioffset.*obj.D.normal;
            else
                obj.U.pts = points + [0,0,1].*ioffset;
                obj.D.pts = points - [0,0,1].*ioffset;
            end            
        end

        function draw(obj, args)
            arguments; obj; args.U=true; args.D=true; end;
            if isempty(obj.U.pts); error("No sources to draw."); end
            
            % Draw the source points
            %hold on
            if args.U == true
                scatter3(obj.U.pts(:,1), obj.U.pts(:,2), obj.U.pts(:,3), ...
                    LineWidth=2, MarkerEdgeColor='#A2142F', ...
                    MarkerFaceColor='#A2142F', SizeData=3);
            end
            if args.D == true
                scatter3(obj.D.pts(:,1), obj.D.pts(:,2), obj.D.pts(:,3), ...
                    LineWidth=1, MarkerEdgeColor='#000000', Marker='o', ...
                    MarkerFaceColor='#000000', SizeData=3);
            end
            %hold off
        end
    end
end