classdef Proxy < handle
    % Proxy is an artificial sphere of far-field source points for the 
    % MFS cell schema

    properties
        npts     % Number of points used to generate proxy sources
        zpos     % Vertical offset of the proxy sphere within the MFS cell
        radius   % Radius of the proxy sphere
        fib      % Use Fibonacci Sphere quadrature
        pts      % (npts^2)x3 source points generated for the proxy sphere
        xi       % (npts^2)x3 tangential component of source points
        rho      % (npts^2)x3 tangential component of source points
        normal   % (npts^2)x3 normal component of source points
    end

    methods
        function obj = Proxy(args)
            arguments; args.zpos=0; args.npts=20; 
                args.radius=1.5; args.fib=true; end
            obj.zpos   = args.zpos;
            obj.npts   = args.npts;
            obj.radius = args.radius;
            obj.fib    = args.fib;

            % Build the proxy
            obj.build();
        end

        function build(obj)
            % Generate a Fibonacci Sphere quadrature
            if obj.fib
                golden = (1+sqrt(5))/2;
                idx    = 0:obj.npts^2-1;
                phi    = acos(1-(2*idx+1)/obj.npts^2);
                theta  = mod(2*pi*idx/golden, 2*pi);
                p=phi(:); t=theta(:);
            % Generate a spiraled quadrature
            else
                pquad = linspace(0,pi,obj.npts+2); pquad = pquad(2:end-1);
                tquad = linspace(0,2*pi,obj.npts+1); tquad = tquad(2:end);
                [phi, theta] = meshgrid(pquad, tquad); p=phi(:); t=theta(:);
            end
          
            % Create the source points and component vectors
            obj.rho    = [-cos(t).*cos(p) -sin(t).*cos(p) sin(p)];
            obj.xi     = [-sin(t)          cos(t)         0.*t  ];
            obj.normal = [ sin(p).*cos(t)  sin(p).*sin(t) cos(p)];
            obj.pts    = obj.normal*obj.radius + [0 0 obj.zpos];
        end

        function draw(obj)
            if isempty(obj.pts); error("No proxy points to plot."); end 

            % Plot the proxy points
            scatter3(obj.pts(:,1), obj.pts(:,2), obj.pts(:,3), ...
                     LineWidth=1, MarkerEdgeColor='#0072BD', SizeData=5);
        end
    end
end