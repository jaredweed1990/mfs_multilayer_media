classdef Box < handle
    % Box is a representation of the MFS cell boundary imposed on a Medium 
    % (layer) within the MFS cell formulation as a collection of artifical 
    % surfaces in the four cardinal directions. The front, back, left, and
    % right "surfaces" are uniformly distributed target points spanning the
    % height and width or length of the cell.
    %
    % NOTE: The normal directions for a Box are considered to be both in
    % the positive y- and x- directions.

    properties
        intfu  % Upper Interface handle containing @f, @fdx, @fdy and zpos
        intfd  % Lower Interface handle containing @f, @fdx, @fdy and zpos
        npts   % npts^2 points used to discretize targets on each wall
        offset % Vertical offset of cell wall target points from interface
        cheby  % Use a Chebychev quadrature scheme
        L      % Left artificial targets struct (see Box method)
        R      % Left artificial targets struct (see Box method)
        B      % Left artificial targets struct (see Box method)
        F      % Left artificial targets struct (see Box method)
    end

    methods
        function obj = Box(intfu, intfd, args)
            arguments
                intfu
                intfd
                args.npts=20
                args.offset=0
                args.cheby=false
            end
            if ~isa(intfu, 'Interface'); error('intfu must be an Interface.'); end
            if ~isa(intfd, 'Interface'); error('intfd must be an Interface.'); end
            obj.intfu  = intfu;
            obj.intfd  = intfd;
            obj.npts   = args.npts;
            obj.offset = args.offset;
            obj.cheby  = args.cheby;

            % Initialize cell wall target points
            s=struct(); s.pts=[]; s.normal=[];
            obj.L=s; obj.R=s; obj.B=s; obj.F=s;

            % Build the box
            obj.build();
        end

        function build(obj)
            % Generate a quadrature for the target points
            zero   = zeros(obj.npts^2, 1);
            one    = ones(obj.npts^2, 1);
            height = obj.intfu.zpos - obj.intfd.zpos;
            if obj.cheby
                quad  = -0.5+(1/2)*(cos(linspace(pi,0,obj.npts))+1); 
                zquad = (height/2)*(cos(linspace(pi,0,obj.npts))+1); 
            else
                quad  = linspace(-0.5, 0.5, obj.npts);
                zquad = linspace(0, height, obj.npts);
            end
            [xyp,zp] = meshgrid(quad, zquad); xy=xyp(:); z=zp(:);

            % Calculate the normal component vectors
            obj.L.normal = [one, zero, zero];
            obj.B.normal = [zero, one, zero];
            obj.R.normal = obj.L.normal;
            obj.F.normal = obj.B.normal;

            % Create the target points
            x=zero-0.5; y=xy;
            obj.L.pts = [x, y, obj.intfd.f(x,y) + obj.intfd.zpos + obj.offset + ...
                               z.*(1 + obj.intfu.f(x,y) - obj.intfd.f(x,y) - obj.offset)];
            y=zero-0.5; x=xy;
            obj.B.pts = [x, y, obj.intfd.f(x,y) + obj.intfd.zpos + obj.offset + ...
                               z.*(1 + obj.intfu.f(x,y) - obj.intfd.f(x,y) - obj.offset)];
            obj.R.pts = obj.L.pts + obj.L.normal;
            obj.F.pts = obj.B.pts + obj.B.normal;  
        end

        function draw(obj, args)
            arguments
                obj
                args.L=true
                args.R=true
                args.F=true
                args.B=true
                args.normals=false
            end
            if isempty(obj.B.pts); error("No box points to plot."); end
            sz=0.02; % Scale of component vectors
            hold on;

            % Draw the left wall target points
            if args.L
                x=obj.L.pts(:,1); y=obj.L.pts(:,2); z=obj.L.pts(:,3);
                scatter3(x, y, z, 6, 'o', 'filled', MarkerEdgeColor='none', ...
                    MarkerFaceColor='#558C30', MarkerFaceAlpha=0.6);
                
                % Draw the normal component vectors
                if args.normals
                   quiver3(x, y, z, sz*obj.L.normal(:,1), sz*obj.L.normal(:,2), ...
                        sz*obj.L.normal(:,3), 'b', 'LineWidth', 1, 'AutoScale', 'off');
                end
            end

            % Draw the right wall target points
            if args.R
                x=obj.R.pts(:,1); y=obj.R.pts(:,2); z=obj.R.pts(:,3);
                scatter3(x, y, z, 6, 'o', 'filled', MarkerEdgeColor='none', ...
                    MarkerFaceColor='#558C30', MarkerFaceAlpha=0.6);
                
                % Draw the normal component vectors
                if args.normals
                   quiver3(x, y, z, sz*obj.R.normal(:,1), sz*obj.R.normal(:,2), ...
                        sz*obj.R.normal(:,3), 'b', 'LineWidth', 1, 'AutoScale', 'off');
                end
            end

            % Draw the back wall target points
            if args.B
                x=obj.B.pts(:,1); y=obj.B.pts(:,2); z=obj.B.pts(:,3);
                scatter3(x, y, z, 6, 'o', 'filled', MarkerEdgeColor='none', ...
                    MarkerFaceColor='#558C30', MarkerFaceAlpha=0.6);
                
                % Draw the normal component vectors
                if args.normals
                   quiver3(x, y, z, sz*obj.B.normal(:,1), sz*obj.B.normal(:,2), ...
                        sz*obj.B.normal(:,3), 'b', 'LineWidth', 1, 'AutoScale', 'off');
                end
            end

            % Draw the front wall target points
            if args.F
                x=obj.F.pts(:,1); y=obj.F.pts(:,2); z=obj.F.pts(:,3);
                scatter3(x, y, z, 6, 'o', 'filled', MarkerEdgeColor='none', ...
                    MarkerFaceColor='#558C30', MarkerFaceAlpha=0.6);
                
                % Draw the normal component vectors
                if args.normals
                   quiver3(x, y, z, sz*obj.F.normal(:,1), sz*obj.F.normal(:,2), ...
                        sz*obj.F.normal(:,3), 'b', 'LineWidth', 1, 'AutoScale', 'off');
                end
            end
            hold off;
        end
    end
end