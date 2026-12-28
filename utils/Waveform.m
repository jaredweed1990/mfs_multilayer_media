classdef Waveform < handle
    % Waveform is a representation of a propagating waveform within the MFS
    % cell formulation. It contains the three component vectors of the
    % waveform <U, E, H>, along with the innate properties about its
    % direction, frequency, and phase offset.
    %
    % NOTE: Waveform stores information about the media present within the
    % MFS cell.

    properties
        media  % cellarray containing Medium objects
        phi    % Azimuthal angle from positive-z
        theta  % Polar angle from positive-x
        omega  % Angular frequency of the wavevector
        phase  % {x,y} Bloch phase offset of the wavevector at the boundary
        k      % Wavenumber for each media layer
        U      % Incident wave vector
        E      % Electric field wavevector
        H      % Magnetic field wavevector
    end

    properties (Dependent)
        mu     % Permeability of the magnetic field in each media
        eps    % Permittivity of the electric field in each media
    end
    
    methods
        function obj = Waveform(media, args)
            arguments
                media;
                args.theta     = 0;
                args.phi       = 3*pi/4;
                args.omega     = 1;
            end
            if ~isa(media, 'cell'); error('media must be cellarray.'); end
            if ~all(cellfun(@(x) isa(x, 'Medium'), media))
                error('media cellarray contains non-Medium objects.');
            end
            if ~(pi/2 < mod(args.phi,2*pi) && mod(args.phi,2*pi) < 3*pi/2)
                error('incident waveform phi must be within (pi/2, 3*pi/2).')
            end
            obj.media     = media;
            obj.theta     = args.theta;
            obj.phi       = args.phi;
            obj.omega     = args.omega;

            % Build the waveform
            obj.build();
        end

        function mu = get.mu(obj)
            mu = cellfun(@(x) x.mu, obj.media);
        end

        function eps = get.eps(obj)
            eps = cellfun(@(x) x.eps, obj.media);
        end

        function build(obj)
            
            % Calculate wavenumbers
            obj.k = obj.omega*sqrt(obj.eps.*obj.mu);

            % Calculate wavevectors
            p=obj.phi; t=obj.theta;
            obj.U = [ sin(p).*cos(t)  sin(p).*sin(t) cos(p)];
            obj.E = [-sin(t)          cos(t)         0.*t  ];
            obj.H = [-cos(t).*cos(p) -sin(t).*cos(p) sin(p)];

            % Scale the wavevectors
            obj.U = obj.k(1)*obj.U;
            obj.H = 1/(obj.mu(1)*obj.eps(1))*obj.H;

            % Calculate the phase offset
            obj.phase = exp(1i*obj.U);
        end

        function rtn = incidentPower(obj)
            % Calculates the incident power of the Waveform
            % Ref: Efficient numerical solution of electromagnetic 
            % scattering from doubly-periodic arrays of axisymmetric 
            % objects, pp23 (App.B)
            scalar = -(1/2)/(obj.omega*obj.mu(1));
            tmp = obj.U(3)*(obj.E(1)^2+obj.E(2)^2) ...
                - obj.U(1)*obj.E(1)*obj.E(3) ...
                - obj.U(2)*obj.E(2)*obj.E(3);
            rtn = scalar*real(tmp);
        end

        function phase = phaseAt(obj, x, y)
            % Calculate the phase of the waveform at (x,y,z=0) 
            phase = obj.phase(1).^x.*obj.phase(2).^y;
        end

        function draw(obj, args)
            arguments; obj; args.tail=0; end
            if isempty(obj.U); error("No wave vectors to draw."); end
            hold on;
            
            % Prepare for drawing
            u = normalize(obj.U, "norm");
            e = 0.3*normalize(obj.E, "norm");
            m = 0.3*normalize(obj.H, "norm");
            x=-0.5*cos(obj.theta); y=-0.5*sin(obj.theta); z=args.tail;
            
            % Draw the component wavevectors
            quiver3(x, y, z, u(1), u(2), u(3), ...
                    LineWidth=3, MaxHeadSize=7, Color='b');
            quiver3(x, y, z, e(1), e(2), e(3), ...
                    LineWidth=2, MaxHeadSize=5, Color='r');
            quiver3(x, y, z, m(1), m(2), m(3), ...
                    LineWidth=2, MaxHeadSize=5, Color='g');
            hold off;
        end
    end
end

