classdef Medium < handle
    % Medium is a simple representation of a permeable layer within the MFS 
    % cell formulation. It contains only information about its permeability
    % and permittivity and can calculate the wavenumber of a propagating
    % wavevector of frequency omega.
    %
    % NOTE: The media is assumed to be isotropic.

    properties
        eps % Medium permittivity of electric field
        mu  % Medium permeability of magnetic field
    end

    methods
        function obj = Medium(args)
            arguments; args.eps=1; args.mu=1; end
            obj.eps = args.eps;
            obj.mu  = args.mu;
        end

        function rtn = fk(obj, omega)
            % Calculate the wavenumber inside the Medium
            rtn = omega*sqrt(obj.eps*obj.mu);
        end
    end
end
