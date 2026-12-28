classdef Proxy < handle
    % Proxy is an artificial ellipsoid representing an artificial point
    % cloud of far-field source points from distant-neighbor cells
    % within the periodization scheme. Each Proxy in the formulation 
    % corresponds with a Medium (layer).
    % 
    % NOTE: Proxy objects by default are spherical, but can be adapted to
    % be ellipsoidal in shape. Additionally, the default quadrature is
    % uniformly ring-distributed along the z-axis.

    properties
        npts   % npts^2 points used to discretize ellipsoid sources
        zpos   % Vertical offset of ellipsoid within the MFS cell
        rtheta % Equatorial radius of the ellipsoid
        rphi   % Polar radius of the ellipsoid
        fib    % Use Fibonacci quadrature
        pts    % Set of {x,y,z} source points for the ellipsoid
        rho    % Primary tangential component vectors of <pts>
        xi     % Secondary tangential component vectors of <pts>
        normal % Normal component vectors of <pts>
    end

    methods
        function obj = Proxy(args)
            arguments; args.zpos=0; args.npts=20; args.rtheta=1.5; 
                args.rphi=1.5; args.fib=false; end
            obj.zpos   = args.zpos;
            obj.npts   = args.npts;
            obj.rtheta = args.rtheta;
            obj.rphi   = args.rphi;
            obj.fib    = args.fib;

            % Build the Proxy
            obj.build();
        end

        function build(obj)
            % Generate a Fibonacci spiral quadrature
            if obj.fib
                golden = (1+sqrt(5))/2;
                idx    = 0:obj.npts^2-1;
                phi    = acos(1-(2*idx+1)/obj.npts^2);
                theta  = mod(2*pi*idx/golden, 2*pi);
                p=phi(:); t=theta(:);
            
            % Generate a uniform ring quadrature
            else
                pquad=linspace(0,pi,obj.npts+2); pquad=pquad(2:end-1);
                tquad=linspace(0,2*pi,obj.npts+1); tquad=tquad(2:end);
                [phi, theta] = meshgrid(pquad, tquad); p=phi(:); t=theta(:);
            end
          
            % Create the source points and component vectors
            obj.rho    = [-cos(t).*cos(p) -sin(t).*cos(p) sin(p)  ];
            obj.xi     = [-sin(t)          cos(t)         0.*t    ];
            obj.normal = [ sin(p).*cos(t)  sin(p).*sin(t) cos(p)  ];
            projection = [ obj.rtheta      obj.rtheta     obj.rphi];
            obj.pts    = obj.normal.*projection + [0 0 obj.zpos];
        end

        function draw(obj, args)
            arguments; obj; args.vectors=false; args.sphere=false; end
            if isempty(obj.pts); error("No proxy points to plot."); end
            sz = 0.15; % Scale of component vectors
            x=obj.pts(:,1); y=obj.pts(:,2); z=obj.pts(:,3);
            hold on;

            % Draw the proxy source points
            scatter3(x, y, z, 15, 'o', 'filled', MarkerFaceColor='#000000', ...
                MarkerEdgeColor='none', MarkerFaceAlpha=1);

            % Draw a transparent sphere
            if args.sphere
                ax = gca;
                clim(ax, 'manual');
                [X, Y, Z] = sphere(50);
                surf(obj.rtheta*X, obj.rtheta*Y, obj.rphi*Z + obj.zpos, ...
                    'FaceColor', [0.5 0.5 0.5], ...
                    'FaceAlpha', 0.15, ...
                    'EdgeColor', 'none');
            end

            % Draw the components vectors
            if args.vectors
                x=obj.pts(:,1); y=obj.pts(:,2); z=obj.pts(:,3);
                quiver3(x, y, z, sz*obj.rho(:,1), sz*obj.rho(:,2), sz*obj.rho(:,3), ...
                        'r', 'LineWidth', 2, 'AutoScale', 'off');
                quiver3(x, y, z, sz*obj.xi(:,1), sz*obj.xi(:,2), sz*obj.xi(:,3), ...
                        'b', 'LineWidth', 2, 'AutoScale', 'off');
                %quiver3(x, y, z, sz*obj.normal(:,1), sz*obj.normal(:,2), sz*obj.normal(:,3), ...
                %        'g', 'LineWidth', 2, 'AutoScale', 'off');
            end
            axis equal; hold off;
        end
    end
end