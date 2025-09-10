classdef Box < handle
    properties
        intfu  % Upper interface
        intfd  % Lower interface
        npts   % Number of points used to generate cell wall target points
        offset % Vertical offset of cell wall target points from interface
        cheby  % Use a chebychev quadrature scheme
        L      % Left cell wall
        R      % Right cell wall
        B      % Back cell wall
        F      % Front cell wall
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
            [xypts, zpts] = meshgrid(quad, zquad); xy=xypts(:); z=zpts(:);

            % Normals
            obj.L.normal = [one, zero, zero];
            obj.B.normal = [zero, one, zero];
            obj.R.normal = obj.L.normal;
            obj.F.normal = obj.B.normal;

            % Points
            x = zero-0.5; y=xy;
            obj.L.pts = [x, y, obj.intfd.f(x,y) + obj.intfd.zpos + obj.offset + ...
                               z.*(1 + obj.intfu.f(x,y) - obj.intfd.f(x,y) - obj.offset)];
            y = zero-0.5; x=xy;
            obj.B.pts = [x, y, obj.intfd.f(x,y) + obj.intfd.zpos + obj.offset + ...
                               z.*(1 + obj.intfu.f(x,y) - obj.intfd.f(x,y) - obj.offset)];
            obj.R.pts = obj.L.pts + obj.L.normal;
            obj.F.pts = obj.B.pts + obj.B.normal;  
        end

        function draw(obj, args)
            arguments; obj; args.L=true; args.R=true; args.F=true; args.B=true; end
            if isempty(obj.B.pts); error("No layer points to plot."); end
            %tf = ishold;
            %if ~tf; hold on; end

            % Left cell wall
            if args.L
                scatter3(obj.L.pts(:,1), obj.L.pts(:,2), obj.L.pts(:,3), ...
                    LineWidth=1, MarkerEdgeColor='#77AC30', ...
                    MarkerFaceColor='#77AC30', SizeData=1);
            end

            % Right cell wall
            if args.R
                scatter3(obj.R.pts(:,1), obj.R.pts(:,2), obj.R.pts(:,3), ...
                    LineWidth=1, MarkerEdgeColor='#77AC30', ...
                    MarkerFaceColor='#77AC30', SizeData=1);
            end

            % Back cell wall
            if args.B
                scatter3(obj.B.pts(:,1), obj.B.pts(:,2), obj.B.pts(:,3), ...
                    LineWidth=1, MarkerEdgeColor='#77AC30', ...
                    MarkerFaceColor='#77AC30', SizeData=1);
            end

            % Front cell wall
            if args.F
                scatter3(obj.F.pts(:,1), obj.F.pts(:,2), obj.F.pts(:,3), ...
                    LineWidth=1, MarkerEdgeColor='#77AC30', ...
                    MarkerFaceColor='#77AC30', SizeData=1);
            end
            %if ~tf; hold off; end
        end
    end
end